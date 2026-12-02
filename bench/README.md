# PILOTS benchmarking

This folder contains a small, maintainable Python benchmark driver.

## Build first

```bash
mkdir -p build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . -j
```

## Run benchmark

From the project root:

```bash
python3 bench/run_benchmark.py --pilots ./build/pilots --config tests/configs/msd.ini --threads 1,2,4,8 --runs 3
```

It writes:
- `benchmark.csv` (default)
- per-run output directories under `bench/_runs/`

The script reads each run's `results.json` to extract wall time and breakdowns.

## Measure offline input traffic and peak memory

On Linux, build the previous and current CLI with the same settings. Run
from the current checkout with Python 3, a C compiler named `cc` and access
to the child's I/O counters in procfs. Allow at least 1.1 GiB of free
disk space for the defaults. Each case creates and removes its own
temporary data. Neither measurement includes input generation.

```sh
python3 bench/stream_io.py --baseline ../previous/build/pilots --pilots ./build/pilots --sizes-mib 64 1024 > stream.json
```

The script repeats a manufactured lattice of 8,192 atoms at increasing
step numbers, rounding the requested file size up to a whole frame.
It declares the frame count, enables input hashing and computes two
static maps (number and charge) in one run. It checks the final frame
inventory, equal fingerprints and byte-identical tables. The repeated
coordinates provide no information about dynamics.

Divide `rchar` by `input_bytes` to estimate the number of logical reads
of the dump. Startup and configuration reads add a small overhead.
`read_bytes` measures storage reads attributed to the process and can
be zero for cached data. The script runs the baseline first, once per
size, with no cache eviction. Wall times alone cannot establish a
speedup. Peak RSS in KiB describes the child CLI. Exact correlators
can require memory that grows with the length of the selected window.

Results for this change on Linux x86-64, GCC 14.2, both CLI builds
static, `-O2`, one thread, OpenMP off. The baseline was `8946e875`.

| Input bytes | Frames | Baseline rchar | Current rchar | Baseline peak RSS (KiB) | Current peak RSS (KiB) |
|---:|---:|---:|---:|---:|---:|
| 67,225,405 | 217 | 134,458,204 | 67,232,799 | 4,636 | 4,652 |
| 1,073,751,826 | 3,466 | 2,147,511,048 | 1,073,759,222 | 4,504 | 4,556 |

The difference in logical reads equaled the input size in both cases.
All four processes reported zero storage reads. The larger case took
7.80 s before and 7.89 s after the change.
