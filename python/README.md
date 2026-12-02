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
[`projected_accessibility` measures](../docs/sphinx/source/measures-reference.rst).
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
