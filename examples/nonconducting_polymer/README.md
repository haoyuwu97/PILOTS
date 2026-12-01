# Monomer motion at irregular save times

A neutral, three-bead polymer segment translates along the x axis by 1 Å per integration step, crossing a periodic boundary. Two bonds define the chain. A stationary, unbonded tracer has the same atom type as the monomers. The two MSD measures select the bonded atoms from the topology and use their unwrapped positions. Drift removal is disabled to retain the prescribed translation.

This manufactured trajectory tests how the exact mean-squared displacement (MSD) estimator groups time origins. All lengths are in ångströms. One integration step lasts 0.5 ps (`dt = 5e-13` s). The four saved steps are 0, 1, 3 and 6.

From the repository root, run the installed CLI.

```sh
pilots --config examples/nonconducting_polymer/msd.ini
```

The output tables appear in `examples/nonconducting_polymer/results/`. Each pair of frames separated by *d* integration steps contributes *d*² Å² to the MSD, averaged over the three monomers. The six pairs of frames span 1, 2, 3, 3, 5 and 6 steps.

| Grouping | Lag | Physical durations in the group (ps) | Frame pairs | Mean time (ps) | MSD (Å²) |
|---|---:|---|---:|---:|---:|
| Saved-frame index | 1 | 0.5, 1.0, 1.5 | 3 | 1.0 | 14/3 |
| Saved-frame index | 2 | 1.5, 2.5 | 2 | 2.0 | 17 |
| Saved-frame index | 3 | 3.0 | 1 | 3.0 | 36 |
| Integration steps | 1 | 0.5 | 1 | 0.5 | 1 |
| Integration steps | 2 | 1.0 | 1 | 1.0 | 4 |
| Integration steps | 3 | 1.5, 1.5 | 2 | 1.5 | 9 |
| Integration steps | 5 | 2.5 | 1 | 2.5 | 25 |
| Integration steps | 6 | 3.0 | 1 | 3.0 | 36 |

In `msd_by_frame.dat`, the two-frame lag is plotted at its mean time of 2 ps. Its contributing displacements span 1.5 and 2.5 ps. In `msd_by_step.dat`, each row groups displacements at a single physical duration. The `time` column uses seconds. Multiply `min_dtimestep` and `max_dtimestep` by 0.5 ps to recover the duration range represented in a row. The four prescribed frames verify the estimator and provide no diffusion coefficient or sampling uncertainty.
