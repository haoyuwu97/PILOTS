# pilotsio

`pilotsio` is a pure-Python wrapper for the **PILOTS** trajectory analysis runner.

It provides:

- A small **configuration DSL** to build PILOTS INI configs from Python.
- A `run()` helper that executes the `pilots` binary via `subprocess`.
- A results helper that loads `results.json` and reads output datasets.

## Important

`pilotsio` does **not** compile or bundle the `pilots` C++ binary.
You must install/build `pilots` separately and make it discoverable via:

- `PILOTS_BIN=/path/to/pilots` (recommended), or
- putting `pilots` (or `pilots.exe`) on your `PATH`.

## Installation (from the PILOTS repository)

From the repository root:

```bash
python -m pip install ./python
```

Optional (for DataFrame loading):

```bash
python -m pip install "./python[pandas]"
```

Use `PilotsResults(Path("copied-output"))` to read a complete results directory
after moving it. The reader uses `run.output_dir` in the index to locate the
same dataset inside the copy. Preserve nested directories. Files deliberately
written to an external absolute path still use that path.

For time-resolved observables, `general.dt` is seconds per simulation
timestep. For example, a 2 fs step with frames saved every 600 steps gives
1.2 ps between saved frames.

## Streaming frames from another engine

The adapter consumes a stream of snapshots with stable atom IDs and unwrapped
Cartesian coordinates. An engine-specific loader supplies these values. The
producer declares the model, parent, protocol, type-to-species map, length
unit (`nm` or `angstrom`) and duration of one integration step in seconds.

```python
from pilotsio import PilotsConfig, TrajectoryFrame, run, write_frameset

# Manufactured motion in a two-nanometer periodic cube.
box = (0, 2, 0, 2, 0, 2, 0, 0, 0)
frames = (TrajectoryFrame(step, box, [(41, 7, x, 0, 0)])
          for step, x in [(0, 0.1), (100, 0.3)])
write_frameset("sample.frames", frames, length_unit="nm", step_seconds=2e-15,
               model_id="fixture_v1", parent_id="cell_A", protocol_id="translated",
               species={7: "tracer"})

config = PilotsConfig().general(input_format="pilots_frames_v1", dt=2e-15,
                                expected_timestep_stride=100)
config.group("tracer", "species:tracer")
config.measure("msd", type="msd", group="tracer", correlator="exact", lag_axis="timestep",
               frame_end=1, remove_drift=False)
result = run(config, dump="sample.frames", output_dir="out", workdir=".")
```

The displacement is 2 Å in 0.2 ps, giving MSD 4 Å². The nine box values are
the true cell bounds `xlo, xhi, ylo, yhi, zlo, zhi` followed by the
restricted-triclinic tilts `xy, xz, yz`. Each atom row is
`(id, type, xu, yu, zu)`. With `include_molecule_ids=True`, use
`(id, type, mol, xu, yu, zu)`. The three axes are periodic. Frame iteration
is lazy. The writer buffers one frame when its row iterator has no length.
Source errors leave an existing destination file intact.

## Stream coordination counts by atom

Existing `coordination` measures still produce summary tables. To get one row
per center per frame, rerun with `output_mode="per_center"` and set
`general.expected_frame_count` to the known count for the **whole input**.
Summary tables cannot recover individual counts.

For a 100-frame frameset with a 2 fs timestep and atom types 1 and 2, the
following example counts type 2 neighbors within 3 Å of each type 1 center.

```python
from pilotsio import PilotsConfig, run

config = PilotsConfig().general(input_format="pilots_frames_v1", dt=2e-15,
                                expected_frame_count=100)
config.group("centers", "type:1").group("neighbors", "type:2")
config.measure("counts", type="coordination", group="centers", group_b="neighbors",
               r_cut=3.0, output_mode="per_center")
result = run(config, dump="sites.frames", output_dir="out", workdir=".")
for row in result.iter_coordination("counts"):
    print(row["timestep"], row["atom_id"], row["cn"])
```

The count includes neighbors at the cutoff and excludes the center itself.
`frame` is zero-based. `time` is the absolute timestep multiplied by `run.dt`,
in `run.dt_unit`. All fields except `time` are integers. Use this iterator for
large atom IDs and timesteps because `load_dataset_table` converts them to floats.

Read through the end of the file before accepting a result. A missing final
row or frame raises `ValueError` only when the iterator reaches the end.
The reader checks consistency with the index and tracks IDs across frames.
It does not recalculate distances from source coordinates.

## Export a geometric probe field

Start with a completed native run. Set `general.expected_frame_count` to
the known input count and configure one or more
[`projected_accessibility` measures](https://github.com/haoyuwu97/PILOTS/blob/4d12980ee7c9bb85f46786dc2e2ed353d48e9c6e/docs/sphinx/source/measures-reference.rst).
Use distinct seeds with otherwise identical settings. For example, given
instances `a` and `b` and saved steps 17, 19 and 21, extract the first
two frames with either interface.

```python
from pathlib import Path
from pilotsio import PilotsResults

field = PilotsResults(Path("results")).probe_field(
    ["a", "b"], barrier_kbt=4, first_step=17, last_step=19
)
print(field["steps"], field["axes_uvw"], field["w_kbt"][0][0])
```

```sh
python -m pilotsio.probe results a b --barrier-kbt 4 --first-step 17 --last-step 19
```

Both endpoints are exact, inclusive timestep labels. Set them equal for
one snapshot. The reader checks the entire selected tables for missing
rows, mismatched clocks, incompatible grids and invalid counts. It reads
the index afresh and records SHA-256 digests of the index and each table.
An irregular clock has no implied missing-step check unless a stride was
declared. The configuration, atom selection and original snapshots need
separate verification. A digest of an output file cannot authenticate
the trajectory that produced it.

Version 1 of this Python result is a PILOTS-side dictionary. The CLI
writes the same result as JSON to standard output. In array order
`[u][v]`, `h` is the accessible fraction and `w_kbt` the dimensionless
cost `-log(h + (1-h)*exp(-barrier_kbt))`. The reference cost in an open
cell is zero. Each included step and seed has equal weight before taking
the logarithm. `box_xyz_angstrom` gives the three [low, high] bounds in
Cartesian order. `axes_uvw` specifies which axis is projected through
its full depth. `n_access_per_seed` retains one paired count field per
seed, summed over the indicated steps. Divide by
`n_trials_per_cell_per_seed` to recover each seed's field.

This producer estimates a morphology-conditional probe cost. It supplies
no measured temperature, ion species assignment, equilibrium free energy
or trajectory interval. Downstream solvers must check these assumptions,
units, reference, data provenance and their own input contract separately.

### Change the spatial resolution

For an aligned grid of uniform cells, pass integer grouping factors in
`[u, v]` order. For example, a native 12 by 20 grid becomes 6 by 5
with the following arguments.

```python
coarse = PilotsResults(Path("results")).probe_field(
    ["a", "b"], barrier_kbt=4, first_step=17, last_step=19,
    coarsen_uv=(2, 4),
)
```

```sh
python -m pilotsio.probe results a b --barrier-kbt 4 --first-step 17 --last-step 19 --coarsen-uv 2 4
```

Both factors must be positive and divide the corresponding native grid
dimension exactly. Grouping starts at the lower bound of each axis.
The reader validates the original table and sums integer hits in each
group for each seed. The box, clock, full projection depth and number
of queries stay fixed. No new independent samples are generated.

The default `(1, 1)` keeps the version 1 output. Other valid factors
return `pilotsio_probe_version = 2`. The fields `native_shape_uv`,
`native_samples_per_cell` and `coarsen_uv` describe how the original
queries were grouped. Interpret `integration` and file hashes on the
native grid. All output arrays, `shape_uv`, `samples_per_cell` and
`n_trials_per_cell_per_seed` describe the grouped grid. Consumers that
require version 1 should reject version 2 until they handle this change.
These versions apply only to the PILOTS producer.

For a fixed barrier and equal volumes and trial counts, the Boltzmann
factor is linear in the hit fraction. Summing hits therefore gives
`exp(-w_group) = mean(exp(-w_native))` within each group. This preserves
the volume integral of the sampled factor, up to numerical precision.
Averaging the costs would underestimate that integral whenever the
costs vary within a group. Conservation here applies to the fixed-field,
ideal dilute equilibrium limit. It does not imply that the coarse grid
preserves transient fluxes or a coupled electrostatic solution.

## Export fixed-box z histograms

Install NumPy separately to use this adapter. Supply the expected SHA-256
of the entire ZIP from your source record. Choose a member prefix and
declare the parent, model, protocol, time per simulation step and length unit.

```python
from pilotsio.histograms import export_counts

export_counts("histograms.zip", "results/run1", "counts.json",
              source_sha256=expected_digest, species=("a", "b"),
              parent_id="p1", model_id="m1", protocol_id="c1",
              dt_fs=0.5, length_unit="angstrom", cells=8, expected_frames=32)
```

Under the prefix, `histogram_mapping.json` must assign all types exactly
once in `species_type_ids`. The file `per_frame_z_histograms.npz` must
contain ordered `steps`, unique `type_ids`, fixed `box_lo` and `box_L`
arrays of shape [frames, 3], and zero-based `raw_counts_i` [types, bins]
and `raw_z_edges_i` [bins + 1] for each frame. Edges must span the
absolute z bounds and match across frames. Each type must retain its
inventory. Folded histograms are ignored.

The adapter rounds evenly spaced raw edge indices to the nearest integer
(ties to even) and sums whole bins. The new JSON file uses schema
`pilotsio.raw_z_counts.v1`. It records the declarations, digest, prefix,
selected type IDs, original steps, absolute `edges_A`, `raw_edge_indices`,
box vectors and integer `counts` [frame, species, cell] in requested
species order. Cell widths and step gaps may vary. Counts refer to
mapped entries and imply no molecular grouping or charge assignment.
The adapter refuses to overwrite an existing file. To reproduce the
export without installing the package, copy `histograms.py` and import
`export_counts` from `histograms` with NumPy installed.

## Compare a region with its complement

Use `pilotsio.regions` after assigning counts to a fixed-volume region. The
input holds one history with constant inventories. Counts can refer to atoms,
molecules or sites. Define the counting rule, boundaries and periodic
convention in `region`. The adapter cannot infer these from counts.

This synthetic example uses four irregularly spaced frames.

```python
import hashlib
import json
from pathlib import Path
from pilotsio.regions import reduce_counts

frames = [dict(step=i, time=i*0.5, counts={"a": a, "b": b})
          for i, a, b in [(0, 0, 1), (2, 1, 2), (5, 3, 1), (8, 2, 1)]]
source = json.dumps(frames).encode()
spec = dict(schema="pilotsio.region_counts.v1",
            parent_id="test", model_id="ideal", protocol_id="fixture",
            region="atoms in the lower half of the periodic box after wrapping",
            source_sha256=hashlib.sha256(source).hexdigest(),
            time_unit="ps", volume_unit="nm^3", whole_volume=100, region_volume=50,
            total_counts={"a": 4, "b": 4}, frames=frames)
Path("counts.json").write_text(json.dumps(spec))
result = reduce_counts(spec, sample_size=2)
assert abs(result["samples"][0]["ratio"]["a"] - 0.6) < 1e-12
```

The equivalent command creates a new output file.

```sh
python -m pilotsio.regions counts.json ratios.json --sample-size 2
```

Use time in fs, ps or ns and volume in `angstrom^3` or `nm^3`. Steps and
times must increase. Gaps are allowed unless you specify `step_stride`
(`--step-stride` on the CLI). The adapter weights all frames equally, even
when gaps vary. It does not estimate missing observations. Every frame must
list exactly the species declared in `total_counts`. The input table is held
in memory. Supply the SHA-256 digest of the source in lowercase hex. The
adapter checks its format only. Verify the source and history separately.

Schema `pilotsio.region_ratios.v1` includes the original metadata, exact
steps and times, and a digest of the input object serialized by Python
`json.dumps` with sorted keys, ASCII escaping and compact separators.
For each sample, frame indices are `start + i*stride` for
`0 <= i < count`. After the full set come contiguous blocks of size
`sample_size`, then equally sized interleaved groups. The size must divide
the frame count. Both designs partition the same history, preserving species
pairing. Adjacent samples or interleaved groups may be correlated.

Each ratio divides the sample's mean region concentration by its mean
complement concentration, both in mol/m³. Zero numerator gives zero. Zero
denominator rejects the reduction. Occupancy ratios alone cannot establish
equilibrium, free energies or independent sampling uncertainty.

### Folded depth counts

The NumPy adapter `pilotsio.folded.export_blocks(archive, prefix, output, ...)`
uses the same ZIP, species, fixed orthogonal box, clock, source digest and
identity declarations as `export_counts`. Replace `cells` with
`expected_bins`, `block_size` and `fold_coordinate`. The latter must exactly
match the mapping's axis definition, including reference and orientation.
The producer is responsible for this definition. PILOTS cannot verify the
fold from counts alone. It reads `fold_counts` [frame, type, bin] and uniform
`fold_edges_fraction` from 0 to 1. Counts by type must conserve inventory
across frames. The adapter holds the compact arrays for one system in memory.

Output `pilotsio.folded_blocks.v1` is a new UTF-8 JSON file with sorted
keys. `counts[b][s][i]` sums counts for bin i of `species[s]` over
`steps[b*block_size:(b+1)*block_size]`. `inventory[s]` is the per-frame
total. Only whole blocks are accepted. Steps increase and may be unevenly
spaced. A count sum gives equal weight to each saved frame. The complete
step list, step duration in fs, fractional edges and box volume in Å³ are
included. Block sums lose within-block timing and cannot recover individual
particle histories. See `tests/installed_folded.py` for a runnable example.

### Project folded counts onto two layers

Use `pilotsio.layers.project` for a piecewise linear rescaling of a folded
depth axis. It accepts one `pilotsio.folded_blocks.v1` document and returns
a `pilotsio.layer_profile.v1` dictionary. The projection has no NumPy
dependency. For example, for a manufactured five-bin, two-species system
whose solid occupies bins 3 and 4, the following uses all complete blocks.

```python
from pathlib import Path
import hashlib, json
from pilotsio.layers import project
raw = Path("blocks.json").read_bytes()
doc = json.loads(raw)
cfg = dict(document_sha256=hashlib.sha256(raw).hexdigest(),
           fold_coordinate="center 1, exterior 0", interface_bin=3, reverse=True,
           layer_names=["solid","liquid"], thickness_nm=[1,3], cells=[2,2],
           mean_mol_m3={"X":5, "Y":1}, blocks=[0,len(doc["counts"])],
           uniform_fraction=0)
result = project(doc, **cfg)
Path("config.json").write_text(json.dumps(cfg))
```

The CLI reads the same two objects and creates a new file.

```sh
python -m pilotsio.layers blocks.json config.json layers.json
```

The digest identifies the canonical UTF-8 JSON emitted by `export_blocks`
(including its final newline). For data exchange, use the expected digest
from a trusted manifest. The fold coordinate must match the source exactly.
`interface_bin` indexes the original fractional edges. `reverse=True`
puts the highest original bin at z=0. Layer names, thicknesses and cell
counts always follow increasing device z. Block indices are zero-based and
exclude the end index. Samples have equal weight regardless of time gaps.

Within each layer the algorithm splits the observed mass using exact integer
bin overlaps, assuming uniform density inside each source bin. Whole-device
mean concentrations in mol/m³ and thicknesses in nm are required inputs.
By default the result preserves each species' observed fraction in each layer. The
optional uniform fraction from 0 to 1 mixes the profile with its own layer
mean. Zero cells stay zero by default. An empty layer stays empty even with
mixing. Original window count sums, steps and model identities accompany
the projected concentrations. These are conditional initial profiles without
lateral information, transport coefficients or thermodynamic calibration.
Run `python -I tests/installed_layers.py` from this directory after installing.

To reuse the measured depth distribution with externally supplied inventories,
add `first_layer_fraction` to the Python arguments or CLI config.

```python
cfg.update(first_layer_fraction={"X":0.25, "Y":0.5},
           empty_layer_policy="uniform")
result = project(doc, **cfg)
```

Specify one finite fraction in [0, 1] per species for `layer_names[0]`
after orientation. The second layer receives the complement. Each layer's
observed profile is rescaled to the assigned inventory before mixing with
its new layer mean. Whole-device means are unchanged.

The default policy `"error"` rejects a positive allocation to an empty
source layer even at full mixing. Select `"uniform"` explicitly to fill
that species uniformly in the layer. Select `"interface"` to place the
entire allocation in the last cell of the first layer or the first cell
of the second. The assumed width and resulting concentration then depend
on the target grid spacing. Mixing applies only to layers with observed
counts. A zero allocation always gives zero.
When an allocation is supplied, the result includes
`observed_first_layer_fraction`, `first_layer_fraction`,
`empty_layer_policy` and `empty_source_layers`. Each empty entry records
`species`, `layer` and whether `fallback_used` supplied positive mass.
The digest and steps describe the shape source only. Record the origin of
external fractions separately. Using a later observation as the allocation
conditions the result on that observation.

### Export a chronological series from the source ZIP

Install the histograms extra with `python -m pip install ".[histograms]"`
from this directory. The series exporter calls `export_blocks` for one
parent and `project` for each complete block. It uses each block's observed
distribution without mixing or external inventory assignments. The caller
supplies the interface edge, orientation, geometry and whole-device means.
Keep the receipt with the CSV to retain parent, model and clock information.

For example, save this as `series.json` after supplying the trusted
archive SHA-256 and adapting the values to your data.

```json
{
  "folded": {
    "prefix": "s", "source_sha256": "<64 lowercase hex digits>",
    "parent_id": "p", "model_id": "m", "protocol_id": "r",
    "dt_fs": 2, "length_unit": "angstrom", "species": ["A"],
    "fold_coordinate": "center 1, exterior 0",
    "block_size": 2, "expected_frames": 4, "expected_bins": 2
  },
  "layers": {
    "interface_bin": 1, "reverse": true,
    "layer_names": ["solid", "liquid"], "thickness_nm": [1, 3],
    "cells": [1, 2], "mean_mol_m3": {"A": 3}
  }
}
```

```sh
python -I -m pilotsio.series input.zip series.json new.csv > receipt.json
```

In Python, `pilotsio.series.export_series(archive, output, **config)` returns
the receipt. Choose a new CSV path. Rows follow zero-based block, declared
species order and zero-based device cell. Each row gives the first and last
saved step, layer name, left and right cell edges in nm and concentration
in mol/m³. Frames receive equal weight even across gaps. Adjacent blocks
may be correlated.

The receipt gives the verified ZIP digest, both configuration objects,
per-frame inventories in species order and the number of complete blocks.
`document_sha256` identifies the temporary folded JSON. `profiles_sha256`
hashes the complete layer profiles in chronological order, each encoded
as compact, sorted UTF-8 JSON with a trailing LF as in `pilotsio.layers`.
`csv_sha256` hashes the UTF-8 CSV bytes including the header and LF endings.
The exporter holds the CSV in memory and revalidates the folded document
for each block. Use it with compact block series.
Run `python -I tests/installed_series.py` for a manufactured ZIP example.

The [periodic face histogram guide](https://github.com/haoyuwu97/PILOTS/blob/4d12980ee7c9bb85f46786dc2e2ed353d48e9c6e/python/PERIODIC_FACES.md) covers separate inventories on opposite sides of a selected plane and conversion to device cell concentrations.

The [periodic transfer guide](https://github.com/haoyuwu97/PILOTS/blob/4d12980ee7c9bb85f46786dc2e2ed353d48e9c6e/python/PERIODIC_TRANSFER.md) describes remapping multidimensional densities along a periodic axis, including lateral phase shifts and mismatched cell edges.

### Two-time exchange bounds from integer inventories

`pilotsio.exchange.endpoint_exchange_bounds(before, after, population)`
uses counts from two observations of the same closed particle cohort.
The region may follow a material reference frame if its membership rule
is defined at both observations. For instance, 4 of 10 particles inside
at both observations allow 0 through 4 entries, with equally many exits.
The number of particles changing membership can be 0, 2, 4, 6 or 8.
Each admissible pair can be realized by assigning particle identities
to the two endpoint partitions. The intermediate trajectory, crossing
locations, repeated crossings and transit times require additional data.

Arrays of integer counts allow joint frame-pair and species axes.
Use a scalar closed-population size, or provide a same-shaped population
for multiple cohorts. `net_in` is the inward signed change in particles.
`entries_min/max` and `exits_min/max` bound distinct particles outside
then inside or inside then outside, respectively. Choose an entry count
and subtract `net_in` to obtain its compatible exit count. A positive
difference can also arise when the membership surface itself moves.
Install the existing `histograms` dependency extra for NumPy support.

### Time-lagged frame pairs on an irregular observation grid

`pilotsio.sampling.match_lagged_frames` selects the closest later observation
to a specified elapsed time at each origin. Use integer clock ticks, a
positive target lag, and an explicit absolute tolerance in the same unit.
For example, times in integer femtoseconds can be matched to 1 ps with a
50 fs tolerance. The history ID should identify the continuous trajectory,
including its parent, replica, protocol and any analysis partition that must
remain separate. Times must be strictly increasing within each history.

```python
from pilotsio.sampling import match_lagged_frames

pairs = match_lagged_frames([0, 950, 1040, 2010], ["run/A"] * 4,
                            lag=1000, tolerance=50)
assert pairs == [(0, 2, 1040), (2, 3, 970)]
```

Each result contains the original origin and endpoint indices and the actual
elapsed ticks. The tolerance is inclusive, and ties select the earlier of the
two admissible endpoints. Histories may be interleaved. Report unmatched
origins, actual lags and shared endpoints when assessing support. Overlapping
pairs from one trajectory remain correlated.

### Signed net crossings and complete passage across a finite-width interface

`pilotsio.plane_crossings.periodic_plane_crossings` uses identified particles
with wrapped fractional coordinates and explicit integer image flags. A
`PlaneFrame` also carries the wrapped phase and integer image of the reference
plane. Use one consistently oriented periodic lattice axis in both observations.
For orthogonal simulation boxes, the wrapped fractional coordinate is measured
from the current lower box edge. A moving plane needs an independently
determined continuous lift, including its passage across cell boundaries.
The result follows the first frame's ID order even if the second frame is
reordered. Unknown images, changing ID sets and duplicate IDs are errors.

```python
from pilotsio.plane_crossings import PlaneFrame, periodic_plane_crossings

start = PlaneFrame([10, 20], [.25, .49], [0, 0], .50, 0)
end = PlaneFrame([20, 10], [.51, .75], [0, 0], .50, 0)
result = periodic_plane_crossings(start, end, half_width=.10)
assert result.net.tolist() == [1, 1]
assert result.full_band.tolist() == [1, 0]
```

For relative unwrapped endpoints, the signed net count equals the difference
of their integer cell indices. Each counted complete traverse additionally
has observed endpoints on opposite outer sides of the band. The half-width
uses units of one period and must be less than one half. The lower endpoint
is open and the upper endpoint closed in both directions. A moving boundary
can sweep stationary particles. Subframe returns, dwell times and intrinsic
permeabilities require other data. The function uses the NumPy extra.

For the installed command-line entry point, use
`python -m pilotsio.plane_crossings START.json END.json --half-width 0.1`.
Each JSON object contains `ids`, `fractions`, `images`, `plane_fraction` and
`plane_image`. Standard output contains the ordered IDs and their two counts.

### Conditional state counts for irregular observations

Use `pilotsio.state_history.iter_state_triples` to count three successive
sampled states for particles observed by ID. Supply one trajectory and cohort
per call, a strictly increasing integer time and its unit. Particle order
may vary. A change in cohort or history raises an error. State labels and
history IDs must be single printable ASCII tokens. The adapter streams the
input with a three-frame window.

```python
from pilotsio.state_history import StateFrame, iter_state_triples

records = [StateFrame("run1", t, [7], [s]) for t, s in
           [(0, "bath"), (3, "film"), (17, "bath")]]
observation, = iter_state_triples(records, tick_unit="ps")
assert observation.gaps == (3, 14)
assert observation.counts[0].count == 1
```

The denominator for the endpoint retention fraction in a particular
previous/middle state pair is the sum across all following states for that
pair. An empty denominator leaves retention undefined. Distinct gap durations
and overlapping triples require separate interpretation. Even three equal
state labels allow unobserved exits and returns between samples.

For the CLI, write one JSON object per line with keys `history_id`, `tick`,
`ids` and `states`. Run `python -m pilotsio.state_history FRAMES.jsonl
--tick-unit ps`. Each output line gives one triple with its actual ticks, gaps,
cohort size and sparse counts. The CLI may emit valid earlier triples before a
later input error. Check its exit status before accepting a complete run.

### Paired mass or number changes in overlapping bin regions

`pilotsio.stock_contrast.summarize_stock_changes` accepts native histograms,
one integer site-count array with axes (frame, bin) per disjoint species type.
Specify a single history, strictly increasing time ticks with units, paired
origin/endpoint frame indices, half-open bin ranges and a calibrated or assumed
signal weight per site. The union of selected native bins handles overlapping
regions. Pre-summed, overlapping region totals alone do not identify that union.
Use `pilotsio.sampling.match_lagged_frames` to select pairs by physical time,
or pass explicit pairs from a within-history observation protocol.

The result retains exact signed count changes, actual tick pairs, coefficients
and the number of distinct observed endpoints. The reported count covariance
and signal variance use equal pair weights and a population denominator.
Overlapping pairs and intervals remain correlated. These finite-window
moments describe the observed spread, and require separate sampling
information for an interval on a mean or a future trajectory.

```python
from pilotsio.stock_contrast import summarize_stock_changes

out = summarize_stock_changes(
    [0, 2, 5], {"A": [[1, 0], [0, 0], [1, 0]]},
    regions=[(0, 2), (0, 1)], pairs=[(0, 1), (1, 2)],
    weights={"A": 18.}, history_id="liquid1", tick_unit="ps", signal_unit="Da")
assert out["signal_changes"] == [-18., 18.]
```

The installed CLI reads a JSON object with the same arguments via
`python -m pilotsio.stock_contrast COUNTS.json`. Bins must index the same
coordinate at each observation, sites must carry consistent type labels and
all channel weights must use the specified signal unit.

### Directional transport bounds from nested time sampling

`pilotsio.bin_transport.iter_cut_transfers` accepts a stream of registered,
fixed-grid 1D integer histograms from one history. Each frame supplies
`history_id`, integer `tick` and `counts`, a mapping from particle channel to
its histogram. List positive, increasing interior cut indices and the exact
ordered `retained_ticks`, including both endpoints. For cut k the observed
stock counts all bins from k to the final bin. Its increases and decreases
accumulate independently across nested frames, returning directional lower
bounds and signed net change per retained interval, channel and cut. For
example, stock 7 → 5 → 6 gives exit ≥2, entry ≥1 and net −1. Direct endpoint
inspection gives exit ≥1 and entry ≥0.

Use `python -m pilotsio.bin_transport plan.json frames.jsonl`. The plan takes
`history_id`, `tick_unit`, `retained_ticks` and `cuts`. Each result line
records its endpoint ticks, number of fine intervals, channel order and cuts.
Inspect the exit status before accepting a full stream. Missing retained times,
changed channels, shapes or population, and negative or fractional counts
raise errors. Coordinates and disjoint particle definitions must remain
registered across frames. Save boundary definitions, physical units and source
metadata with the output. Counts alone leave sub-frame passages, opposing
switches with the same net stock, and particle identities unresolved.

### Memory between two changes of regional stocks

With the `histograms` extra, `python -m pilotsio.increment_memory path.json`
measures an ordered count-change covariance matrix for one recorded history.
Provide `ticks`, synchronous 1D integer `counts` keyed by channel, `history_id`,
`tick_unit`, and integer `duration`, `gap`, `tolerance` in that unit. The Python
functions `match_increment_windows` and `increment_covariance` also accept
custom ordered observation windows. Gap zero shares the boundary sample;
positive gaps require separated observations. Each eligible origin contributes
once, while different origins may overlap. The output retains actual ticks,
channel means, variances and earlier-to-later cross-covariance in counts squared.
Run each admissible joint time history separately if assignments are ambiguous.
Shared observation error can generate anticorrelation in neighboring changes.
Conversion to physical flux requires separate area, time and event evidence.

### ID-resolved observed passages through a periodic interface band

`python -m pilotsio.core_passages observations.jsonl --half-width 0.01 --tick-unit ps --max-gap 5`
streams passage and end-of-segment records. Each input line contains
`history_id`, integer `tick`, and the wrapped fractional coordinates, integer
image indices, stable IDs and moving plane position accepted by `PlaneFrame`.
Pass `(history_id, tick, PlaneFrame)` triples to the Python function
`iter_core_passages`. A particle may enter a band at one observation and
reach the opposite core several observations later. Each passage is bracketed
by definite observations in distinct lifted cores, and reversals refer to
successive witnessed switches by that ID. Separate plane streams label the
two interfaces of a periodic slab. A wider temporal gap ends each track if
`--max-gap` is supplied. Segment summaries retain all IDs, including IDs that
never reached a core. Earlier residence age and within-bracket recrossings
are unresolved. All widths are fractions of a period, with core k occupying
the half-open interval [k+w,k+1−w).

### Physical-lag context of a joint categorical state

`pilotsio.lagged_context.iter_lagged_contexts` takes one chronological history
of `(history_id, integer_tick, state_mapping)` records. Integer and string
channels are tracked jointly. It retains each central observation, its nearest
strictly past and future observations at specified physical lags, and unmatched
endpoints. An inclusive integer tolerance and the earlier-tick tie rule
fully specify the matches. The optional maximum gap partitions a trajectory
into disconnected observation segments. A second history must be processed
separately. Matching requires memory proportional to the time horizon.
Overlapping triples do not supply independent trajectory replicates.

The command below accepts newline-delimited JSON records with fields
`history_id`, `tick`, and `state`. Omitting `--summary` exports the individual
matching ticks. The summary reports a sparse table with the two conditioning
denominators on exactly the same set of complete triples; missing endpoints
are counted separately. The probabilities describe sampled states. Events
between observations and causes of temporal dependence require other evidence.

```sh
python -m pilotsio.lagged_context records.jsonl --tick-unit ps --past-lag 10 --future-lag 10 --tolerance 1 --max-gap 5 --summary
```

### Finite depth-cell inventories and first moments

`pilotsio.profile_moments.project_profile` works on nonnegative concentrations
in mol/m³ on any finite increasing depth grid in nm. Each region is bounded
by existing cell edges. All leading axes (species, sample or profile) are
processed independently. `retain="inventory"` gives the constant density
consistent with the integrated regional amount. `retain="inventory_centroid"`
also preserves the first depth moment. It selects cell integrals proportional
to cell width times exp(tilt × cell center), with the tilt fitted in each
region. The entropy reference therefore assigns uniform concentration to
physical volume even on unequal cells. This is a representation choice,
not a measured equilibrium profile. Inputs use the piecewise-constant
within-cell convention. A measured subcell centroid can lie outside the
center support of a coarse grid. `reconstruct_region` explicitly rejects
that request and accepts a missing centroid for uniform reconstruction:
`reconstruct_region(amount_nmol_m2, centroid_nm, edges_nm=[0, 1, 2, 5])`.

`python -m pilotsio.profile_moments input.json --retain inventory_centroid`
reads a UTF-8 JSON document such as the example below. The output includes
regional observations, source digest, model and history identity, and
the reconstructed concentration in each original cell. Add
`--expected-sha256 DIGEST` to require a specific input. Install the
`histograms` optional dependency for NumPy.

```json
{"schema":"pilotsio.cell_profile.v1","parent_id":"h1","model_id":"liquid-v1",
 "protocol_id":"sample","depth_unit":"nm","concentration_unit":"mol/m3",
 "edges_nm":[0,1,2,2.5,5],"region_edges_nm":[0,2,5],
 "concentration_mol_m3":{"cation":[1,2,4,3],"anion":[2,1,3,3]}}
```

### Completed core-to-core passages from anonymous inventories

`pilotsio.buffered_passages.iter_buffered_passages` accepts a stream of
`(time, first-core stock, second-core stock)` for a conserved species in two
disjoint cores. The remainder occupies a buffer. A trajectory can pass through
that buffer for several frames before reaching the opposite core. The method
infers sharp, jointly attainable lower bounds in each direction with constant
working memory. Initial buffer occupants have unknown histories. A first visit
alone contributes zero. A gap longer than the optional limit censors the
interval and resets the label history. Counts use exact integers. For
continuous conserved amounts, set `counts=False` and supply extensive values
in the same units throughout. Each stream represents one species, parent,
region definition and conserved total.

Let q denote the amount last seen in the first core. Its feasible interval at
each observation is [first, total − second]. The interval of optimal states is
intersected with the next interval whenever they overlap. If they are disjoint,
the gap is the least possible displacement of q toward the new interval and
is charged to that direction. The two nearest endpoints attain this cost.
A path between successive q values can be realized by retaining all labels
except the required change and distributing each label between its core and
the buffer. Thus both directional bounds are achieved by one assignment.
Sampling retains finite-time information only. Additional offsetting exchanges
and between-frame recrossings can be invisible.

The CSV columns are `time,first,second`. The CLI emits JSON lines with
cumulative amounts, contributing segment number, units and feasible optimal
last-core interval.

```sh
python -m pilotsio.buffered_passages stocks.csv --total 44 --unit ions --time-unit ps
```

### Continuous registration of periodic cell averages

A periodic material profile transferred onto a finite observation grid often
has an unknown lateral origin and orientation. Call
`pilotsio.periodic_registration.match_periodic_averages` to fit one shared
translation to all species, depth rows or other measured features. The last
axis contains increasing spatial cells. Different feature amplitudes may
have different positive reference scales; an explicit mask selects measured
cells. Both coordinate sets use one length unit. The implementation uses
conservative cell-overlap predictions and solves the piecewise quadratic
residual over a full period. It handles nonuniform source and target cells
and includes reflections about the first source edge. Constant fields and
symmetric textures can leave multiple origins or both senses admissible.

```python
from pilotsio.periodic_registration import match_periodic_averages

forward, reflected = match_periodic_averages(
    [0., 1.], [.25, .75], source_edges=[0., 1., 2.],
    target_edges=[0., 1., 2.], max_rms=.03,
)
print(forward.best_phase, forward.min_rms, forward.feasible_intervals)
```

Install the `histograms` extra for NumPy. The command
`python -m pilotsio.periodic_registration observations.json` reads the same
named arguments as JSON and emits both fits. Use the physical noise and units
of the measurement when choosing feature scales and a residual budget.

### Depth redistribution of two conserved cell-average profiles

`pilotsio.profile_displacement.couple_density_profiles` compares two
nonnegative depth densities on increasing, possibly irregular, cell edges.
The profiles describe the same species, area and absolute coordinate in the
same units. For different time blocks retain parent and block keys outside
this per-pair operation. The stock in each input is its density integrated
over length. Each positive integrated stock must match within relative 1e-12.

```python
from pilotsio.profile_displacement import couple_density_profiles

plan = couple_density_profiles([2, 0], [0, 2],
                               source_edges=[0, 1, 2], target_edges=[0, 1, 2])
midpoint = plan.cell_averages(0.5, [0, 0.5, 1.5, 2])
```

`wasserstein_1`, `wasserstein_2` and `signed_mean` are respectively the mean
absolute, root-mean-square and signed mean monotone displacement per unit
stock, all in coordinate units. The first two assume uniform density within
each input cell. With only the cell totals known, `cell_only_lower_bound_1`
gives the infimum W1 over possible within-cell locations. The mass-rank
segments also define a displacement interpolation or an exact conservative
projection at either endpoint. These distributional comparisons do not identify
individual particle paths or a trajectory-derived transport coefficient.

### Reconstruct named species from measured stocks and sampled depth priors

`pilotsio.regional_constraints.reconstruct_species` accepts one nonnegative
reference concentration per species and depth cell. Supply one observed
`inventory_nmol_m2` and `centroid_nm` per region. Set the centroid to
`None` to preserve the prior shape within that region. A measured centroid
exponentially tilts the reference cell populations (concentration times cell
width) to match the observation. An exact endpoint places the entire regional
stock at the endpoint. Zero prior cells retain zero mass; an observation
outside the supported range raises an error. A chosen positive pseudocount
must be included explicitly in the prior, with its provenance recorded.

`python -m pilotsio.regional_constraints constraints.json` accepts schema
`pilotsio.region_constraints.v1`, `parent_id`, `model_id`, `protocol_id`,
`prior_id`, explicit `depth_unit` (nm), `inventory_unit` (nmol/m2) and
`concentration_unit` (mol/m3), `edges_nm`, `region_edges_nm`,
`prior_concentration_mol_m3` keyed by species, and `observations` keyed by
the same species with one stock/centroid record per region. The source
digest can be checked using `--expected-sha256`. The output carries the
source and prior identifiers and is readable by `pilotsio.profile_moments`.
The Python scalar `reconstruct_region` interface also accepts an optional
`prior_concentration_mol_m3`. Existing calls retain their uniform-density
default. A regional centroid constrains the first depth moment; higher
moments remain dependent on the reference distribution.

### Finite exposure on an irregular observation grid

`pilotsio.exposure.average_exposures` returns the mean and time integral of
each observable over explicit acquisition windows. Columns share the original
time grid and integration weights. With times in ns and currents in A/m, the
integral has units of (A/m) ns. Multiply it by 1e-9 for C/m.

```python
from pilotsio.exposure import average_exposures

sample = average_exposures(
    [0, 1, 1, 4], [2., 2., 8., 8.], [[0, 4]],
    segments=["before", "before", "after", "after"], max_gap=3,
)
assert sample.mean[0] == 6.5
```

Linear interpolation is assumed within each recorded interval. The original
spacing and number of intervals contributing to each window are returned in
`largest_spacing` and `intervals`. Adjacent segments can supply both sides
of an instantaneous change at a shared time. An exposure covering unsampled
time between segments raises an error.

### Cyclic scans on nonuniform drive grids

`pilotsio.scan_cycles.integrate_scan_cycle(times, drive, observations)` integrates one outward and return excursion in acquisition order. Install the NumPy extra with `pip install '.[histograms]'`. Input times and drive are one-dimensional vectors. Trailing observable axes may index species, positions, or readouts observed together.

The result exposes the union of drive knots and the opening (increasing minus decreasing branch) on the left and right of each interval. The signed integral has units of observable times drive. The positive and negative integrals split linear zero crossings before accumulation, so cancellation is visible. Differently spaced legs, repeated values during holds, and one-sided observations at a reversal are supported. Matching drive endpoints and exactly one reversal are required. Split repeated cycles before integration. The piecewise-linear interpolation does not infer unsampled curvature or enforce a periodic response.

### Occupied runs from regional counts

`pilotsio.occupancy_runs.iter_occupancy_runs(observations, tick_unit="step", threshold=1, max_gap=None)`
consumes a stream of `(history_id, integer_tick, nonnegative_integer_count)` for one history.
Each output gives the first and last occupied ticks, sample count, peak inventory and the
nearest observed below-threshold ticks on either side. A missing neighbor is labeled
`history_start`, `history_end` or `gap`. A gap greater than `max_gap` starts a new segment.
The iterator uses constant memory. Its runs describe observed regional occupancy.
Individual residence times require stable particle identities, and faster exits or
reentries can occur between any two observations.

### Two-dimensional rectangular cell averages

Use `RectangularGrid(x_edges, z_edges, length_unit)` and
`rectangular_cell_averages(values, source=grid_a, target=grid_b)` from
`pilotsio.rectangular_transfer` with the NumPy extra. Values are signed or
unsigned cell averages with trailing axes (z, x). Species, time or other
leading axes pass through the same overlap calculation. Both grids cover
the same rectangle in the same physical units. The algorithm integrates a
piecewise-constant source field over each target cell and preserves its
area integral. Include a material interface among the target edges when two
regions require separate inventories. For a linear readout defined on the
target cells, exchanging source and target grids maps the readout weights
back to source cells under the area-weighted inner product. A spatially
varying probe can lose information when both the field and the probe are
averaged over coarse cells. Compare its readout across resolutions.

To preserve the charge and dipole of each coarse patch on the original mesh,
use `rectangular_affine_projection(values, grid=fine_grid, blocks=coarse_grid)`.
Block edges must coincide with the original grid edges. Within each block the
area-weighted least-squares fit retains the mean and the resolved lateral and
depth slopes. The reconstruction has the original shape and field units. This
is useful for signed excess densities, where two patches with equal total
charge can produce different electrostatic fields. The fit can overshoot the
input range. For species requiring positivity, use the conservative constant
cell averages or supply a separately verified reconstruction.

### Oriented flux through a face segment

`pilotsio.face_flux.integrate_face_flux` integrates finite-volume face
densities along an exterior or interior mesh plane. Supply the rectilinear
grid, axis normal to the plane, explicit plane index and sign of its normal.
The optional interval clips individual face cells by physical overlap on
a nonuniform grid. Signed real or complex samples may have leading time
and species axes. For example, for an x-directed electric current density
`jx` in A/m², a right-edge contact between z=0 and 12 nm gives

```python
from pilotsio.face_flux import integrate_face_flux
from pilotsio.rectangular_transfer import RectangularGrid

grid = RectangularGrid(x_edges_nm, z_edges_nm, "nm")
current_per_width = integrate_face_flux(
    jx, grid=grid, axis="x", face_index=len(x_edges_nm)-1,
    normal=1, interval=(0., 12.),
)
```

The example returns A/m of out-of-plane width. Molar flux densities return
mol/(m s). To obtain a total current or molar rate, multiply by a physically
specified width in metres. The caller supplies the field's density units and
defines its positive direction. The inputs are densities on staggered faces;
cell-centred estimates do not define the same conservative measurement.

### Depth-weighted cell-average observation

Use `pilotsio.cell_readout.integrate_cell_response` for a nonnegative
dimensionless depth response specified by piecewise-linear segments in the
physical z coordinate. Fractional horizontal and vertical cells contribute
their exact overlap under the finite-volume representation. For instance, a
complex concentration amplitude in mol/m³ can be observed with a triangular
response across three nanometres and a laterally cropped aperture:

```python
from pilotsio.cell_readout import integrate_cell_response
from pilotsio.rectangular_transfer import RectangularGrid

grid = RectangularGrid(x_edges_nm, z_edges_nm, "nm")
obs = integrate_cell_response(concentration, grid=grid, z_knots=[3, 4, 6],
                              response=[0, 1, 0], x_interval=[1.25, 8.75])
amount_per_width = obs.integral_per_width  # mol/m
concentration_mean = obs.weighted_mean     # mol/m³
effective_area = obs.effective_area_m2     # m²
```

The response vanishes outside its knot support; all coordinates must be
inside the mesh. Absolute response scaling changes the effective area and
integral in proportion. The weighted mean divides by that area. To compute
an areal amount per projected aperture width, divide the per-width integral
by the physical x aperture in metres. Leading time, sample or species axes
and complex phase are retained.

### Paired spatial concentration contrast

With the `histograms` extra installed, `pilotsio.paired_concentration.paired_log_contrast`
accepts two synchronous concentration arrays in (observations, fixed cells) order,
cell volumes, and disjoint index lists for the reference and sample regions.
It averages each species over equally weighted observations first. It then
volume-averages the cellwise sum of the two log mean concentrations in each
region. The contrast is reference minus sample. Zero observations contribute
to time averages. When a species is absent throughout the sampled history in
any selected cell, the contrast is undefined (`None`). The result still reports
cellwise positive counts by species, simultaneous detections and the supported
fraction of regional volume. Accepted concentration units are mol/m3, mol/L, mmol/L, sites/nm3 and
sites/angstrom3. Supported volumes use m3, nm3 or angstrom3. The unit
strings and history ID travel with the result. Distinct observation times and prior spatial averaging can both
affect support. Physical interpretation requires the sampling model and the
specified grid. This is a finite-history concentration statistic.

```python
from pilotsio.paired_concentration import paired_log_contrast

summary = paired_log_contrast(
    {"A": [[2, 1], [0, 1]], "B": [[0, 1], [4, 1]]},
    cell_volumes=[1, 1], reference_cells=[0], sample_cells=[1],
    concentration_unit="mol/m3", volume_unit="nm3", history_id="liquid-run",
)
# log(2); the species were seen at different times in reference cell 0.
```

### Gross core passages with unresolved particle identity

Use `pilotsio.passage_bounds.iter_gross_passage_bounds` when only integer
counts in two disjoint cores survive from a trajectory. A saved-frame visit
to the opposite core counts once per particle, even if one or more samples
lie in the intervening band. Each first observed core initializes that
particle. The exact minimum and maximum apply to all identity assignments
consistent with the supplied counts. They are deterministic limits.

```python
from pilotsio.passage_bounds import iter_gross_passage_bounds

rows = [(0.0, 3, 1), (1.0, 2, 2), (2.0, 3, 1)]
last = list(iter_gross_passage_bounds(rows, total=4))[-1]
assert (last.minimum, last.maximum) == (2, 6)
```

Rows hold time and counts in the first and second core of one fixed population.
Use a separate call per parent and species. A positive `max_gap` in the time
column’s units resets memory across acquisition interruptions. The maximum
assumes every allowed identity permutation is accessible. Unseen passages
between saved frames require extra temporal information. Runtime increases
with the number of particles in the intervening band.

### Synchronous profile covariance in temporal blocks

Install the `histograms` extra for NumPy support. `paired_profile_covariance`
accepts a stream of nonempty temporal blocks from one parent. Each frame supplies
one integer step and both concentration profiles on registered cells, in a common
unit. The species-major output preserves every same-cell and cross-cell term.
This permits evaluating an integrated observable with `w @ covariance @ w`.
Supply volume or depth weights in `w` as required by the readout.

```python
import numpy as np
from pilotsio.paired_concentration import paired_profile_covariance

blocks = [
    [(10, {"A": [2, 0], "B": [3, 1]}), (20, {"A": [1, 1], "B": [2, 2]})],
    [(40, {"A": [0, 2], "B": [3, 1]})],
]
obs = paired_profile_covariance(blocks, species=["A", "B"],
                                cells=["lower", "upper"],
                                concentration_unit="mol/m3", history_id="fluid-1")
cov = np.asarray(obs["covariance"])
```

The within-block covariance and covariance of block means sum to the full
finite-record covariance. All three use the total number of observations in
their normalization, including singleton blocks. Their units are the square of
the concentration unit. For the hypothetical product of each block's species
marginals, the within-block cross-species submatrix vanishes, and the between
term and within-species submatrices stay as observed. This construction has
no ensemble independence or prediction-interval interpretation. Missing frames
can be removed jointly before streaming. The SHA-256 covers each decimal step
and a newline, plus one extra newline after each block. Working storage for
spatial covariance is quadratic in the number of cells and constant with
respect to frames and blocks.

### Translation of a measured periodic field across finite apertures

`pilotsio.periodic_readouts.periodic_linear_readouts` carries all field
features through the same continuous translation. Supply intensive values in
(feature, source cell) order, physical edges on both axes of transfer and
weights in (readout, feature, target cell) order. Use the histograms extra.
Each readout contracts these weights with the target cell averages. For a
finite-window average, weight a target cell by its share of the window length.

```python
import numpy as np
from pilotsio.periodic_readouts import periodic_linear_readouts

r = periodic_linear_readouts([[0, 2], [3, 1]], source_edges=[0, 1, 2],
                             target_edges=[0, 1], weights=np.eye(2)[:, :, None])
assert np.allclose(r.mean, [1, 2])
assert np.allclose(r.covariance, [[1/3, -1/3], [-1/3, 1/3]])
assert np.isclose(r.fraction_in_bounds([.5, 1.25], [1.5, 2]), .25)
```

A single source field is periodically repeated with the source coordinate
equal to the target coordinate plus the translation. Each segment between
returned phase edges is affine; component extrema occur at the knots. The
covariance weights translations uniformly over one period. This is a
specified spatial registration ensemble, conditional on the observed field.
With S source cells and T target cells there are at most S(T+1)+2 knots.
Each knot projects the complete field, so both numerical cost and output size
depend on the number of distinct crossings. Whole-period apertures give
translation-invariant means. The joint bounds operation measures the fraction
of the period that obeys all inclusive readout limits simultaneously.
