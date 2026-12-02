# Ionic film across trajectory formats

This manufactured six-site system prescribes the motion of two cations near a matrix and solvent site. Two anions supply reference positions on opposite periodic faces. `film.frames` stores the three frames in the engine-neutral format with distances in nm. The same frames in `reference.dump` use LAMMPS enclosing bounds and unwrapped coordinates in Å. Atom rows are permuted between frames in the interchange file. Each integration step is 0.2 ps.

Run the installed CLI from the repository root.

```sh
pilots --config examples/ionic_film/film.ini
pilots --config examples/ionic_film/native.ini
```

Both configurations select `cation` and `anion`, local type codes 3 and 7. The portable file declares its own species and length unit of nm. The native example reads `reference.dump` in Å and declares the four numeric type labels and the LAMMPS timestep in `native.ini`. Its `metal` timestep of 0.2 ps corresponds to `2e-13` s per integration step. Compare the tables in `results/` and `native-results/` and the source declarations in each `results.json`.

**Coordination.** A 1.75 Å cutoff counts two, two and one unlike-ion contacts at steps 100, 105 and 115. The mean number of anion neighbors per cation is 5/6. One pair crosses the periodic x face. For the other, adding the tilted box vector (2, 16, 0) Å puts the anion 0.3 Å from its cation in the first frame. The `coordination` column of `results/contact.dat` reaches 1/2 at 0.875 Å and 5/6 at 1.75 Å.

**Displacement.** Between successive frames, the first cation moves +1 and +2 Å along x. The second cation moves +1 and −2 Å along z. The exact three-dimensional cation MSD, with drift retained, is 1, 4 and 5 Å² at 1, 2 and 3 ps, respectively. Each lag has one frame pair. These prescribed displacements verify identity and unit conversion. Physical transport or ion association would require sampled molecular trajectories.
