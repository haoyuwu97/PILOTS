# PILOTS: Physical Integrated Library for Observables & Trajectories in Simulations

## Overview
PILOTS is a high-performance, reproducible trajectory-analysis runner for large-scale molecular simulations. The CLI reads LAMMPS text dumps and the engine-neutral PILOTS frame format. C++ applications can register additional readers with the analysis runner.
New observables can be added as *measures*. The platform handles the trajectory loop, selection, topology and graph primitives, auditing, and `results.json` indexing. Each measure declares whether it can restore its accumulated state.

---
## Documentation

- [Online Manual](https://haoyuwu97.github.io/PILOTS/)
- [Quickstart](https://haoyuwu97.github.io/PILOTS/getting-started.html)
- [Configuration](https://haoyuwu97.github.io/PILOTS/config.html)
- [Measures Reference](https://haoyuwu97.github.io/PILOTS/measures-reference.html)
- [Adding a measure](https://haoyuwu97.github.io/PILOTS/adding-measures.html)

---
## Build and install

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
cmake --install build --prefix "$PWD/install"
```

---
## Run

```bash
./install/bin/pilots --config path/to/config.ini --threads 8
```

**Useful CLI helpers**

- `--list-measures` prints the registered measure types.
- `--validate-config` checks the configuration and first frame. Run the analysis to validate subsequent frames.

External C++20 projects can use `find_package(PILOTS 0.2 CONFIG REQUIRED)`
and link `PILOTS::core`. Pass the installation prefix in `CMAKE_PREFIX_PATH`
when configuring the consuming project. The package also exports the CLI as
`PILOTS::pilots`. [C++ installation example](tests/installed_consumer/CMakeLists.txt)

---
Try the [simple-liquid coordination example](examples/simple_liquid/README.md) to check a radius cutoff across a tilted periodic boundary against a hand-counted result.

The [nonconducting-polymer MSD example](examples/nonconducting_polymer/README.md) shows how irregularly spaced frames contribute to displacement estimates at different physical lags. [Trajectory time and lag support](docs/sphinx/source/trajectory-time.rst)

The [ionic film example](examples/ionic_film/README.md) reproduces a contact count and a displacement history in two formats. Its native LAMMPS configuration records the unit style, timestep, atom-type names, model, parent and protocol in the results index.

## Python Wrapper (`pilotsio`)

This repository also ships an optional pure-Python wrapper under `python/`. It provides a small config DSL, a `subprocess` launcher for the `pilots` binary, and a helper for reading `results.json` and text datasets.

From the repository root:

```bash
python -m pip install ./python
export PILOTS_BIN="$PWD/install/bin/pilots"
```

Optional DataFrame support:

```bash
python -m pip install -e "python[pandas]"
```

---
## Capabilities (v1)

- **Reader:** The [portable frames interface](docs/sphinx/source/portable-frames.rst) defines units, species, cell geometry and unwrapped positions in a stream. The native LAMMPS reader accepts Cartesian and scaled coordinates in fully periodic orthorhombic and restricted triclinic cells. Wrapped positions require all three image flags. [Periodic geometry and input formats](docs/sphinx/source/periodic-geometry.rst)
- **Streaming and restart.** Native LAMMPS runs can checkpoint exact MSD and charge displacement together on bounded offline windows. Multitau MSD also supports recovery in follow mode. Use `flush_every_frames` or `flush_every_seconds` to save intermediate state. [Checkpoint configuration and migration](docs/sphinx/source/checkpoint-follow.rst)
- **Topology:** optional loading of LAMMPS data `masses/bonds/angles/dihedrals/impropers`, audited in `results.json`.
- **Selection:** `[groups]` + `[topo_groups]` + boolean combination (`& | !`) with dynamic-selection auditing.
- **Algorithms (K layer):** reusable graph/cluster primitives, shortest paths, descriptors, statistics, mapping/backmapping, polymer classifier.
- **Measure framework:** runner + registry, multiple measures in a single trajectory pass.
- **Outputs:** text datasets plus `results.json` (`schema_version=1.0`) with atomic updates.

---
## File Descriptions

- **`src/`**  
  Measure implementations, registration units, and runner internals.

- **`include/pilots/`**  
  Public headers for core, SDK, algorithms, selection, topology, and correlators.

- **`python/`**  
  Optional pure-Python wrapper and convenience helpers.

- **`docs/`**  
  Long-form documentation sources for the online manual.

- **`tests/`**  
  Smoke-test inputs and regression fixtures.

- **`bench/`**  
  Benchmark-related inputs or performance utilities.

- **`CMakeLists.txt`**  
  CMake build definition for the project.

- **`LICENSE`**  
  The license text for the repository.

---
## Adding a Measure

Copy `src/measures/template_measure.cpp` to a new file under `src/measures/`, implement the physics, and keep the registration line in the same translation unit. No changes to `main` or `Runner` should be needed.

For implementation guidance, see the manual sections on the measure reference, SDK, and developer notes.

---
