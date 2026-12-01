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
