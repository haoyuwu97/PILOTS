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
