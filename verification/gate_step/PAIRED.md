# Pulse and zero-gate reference from a single molecular history

This optional Python example estimates the effect of an applied gate pulse over and above spontaneous relaxation under drain bias. The zero and pulse runs start from identical molecular profiles and share the exact prepared state. Subtract their readouts at matching times. To measure sensitivity to the initial condition, compare that difference to the corresponding difference computed with the next MD block. The resulting error concerns a numerical response under specified assumptions. It cannot validate a device against experiment.

## Reproduce one comparison

Use Python with NumPy and SciPy. Execution was checked on Linux with Python 3.12, NumPy 2.3.5 and SciPy 1.17.0. The integrator extends SciPy BDF through internal attributes, which may differ in other versions. Inputs are the output CSV and standard-output JSON receipt from `pilotsio.series`. A combined JSON document may wrap receipts in a `parents` mapping keyed by CSV filename stem. Use an empty working directory for the outputs. The offset of zero below is an illustrative condition.

```sh
python paired.py profiles.csv receipt.json earlier --W 0 --pair 1 --arm moment
python paired.py profiles.csv receipt.json later --W 0 --pair 1 --arm ref
```

Pair numbers start at 1. Pair 1 uses blocks 0 and 1. Each run creates a new directory. Its final receipt records the input and code fingerprints, MD time support, sample ID and output digests. The input CSV checksum is checked against its receipt. Authenticating a trajectory requires separate verification upstream.

Representations of the first block include full profiles (`depth`), uniform layers (`uniform`), two half-layer means (`halves`), and discrete maximum-entropy profiles preserving each layer's count and mean depth (`moment`). An empty region remains empty. The `film` and `bath` arms preserve only the named layer in full. The `ref` and `future_uniform` arms use the second block and must be reserved for scoring or explicit controls. No material model is fitted.

## Conditions

The reference accepts only Na and Cl in this order, 12 nm film below 12 nm bath, and 6 or 12 cells per layer. Each species has fixed mean 8.98422207108871 mol/m³. The profile initializes a laterally uniform state. A square count of grid cells spans the 60 nm channel and the 24 nm depth.

Poisson charge density is F times Na minus Cl plus the film excess of holes over a fixed background of 10²⁵ immobile negative charges per m³. Initially holes compensate this background. The ideal source and drain are at 0 and −30 mV and maintain the initial hole density. The top gate blocks ions and stores charge. Other external boundaries block ions. Uncontacted faces have zero normal displacement. Each interface flux is shared. `--W` is an assumed common film offset in thermal units for the two ions, relative to zero in the bath. All other coefficients are fixed. Relative permittivities are 30 and 70, temperature is 300 K and diffusivities are 0.02, 0.10 and 0.30 nm²/ns for film ions, bath ions and holes. The method uses Scharfetter–Gummel face fluxes and adaptive BDF with a sparse Poisson constraint and relative tolerance of 10⁻⁷.

## Readouts

The device clock is independent of the molecular clock. The gate switches from 0 to 80 mV at 200 ns and back at 1200 ns. Readings at switches precede the change. In each CSV, `ID` and `IS` are outward hole conduction in µA/m. `Qs`, `Qd` and `Qg` are electrode charges in pC/m. `Sacc`, `Dacc` and `Gacc` are integrated outward terminal charges in pC/m, including displacement impulses. `Scond` and `Dcond` exclude displacement. The gate has no Faradaic term. `Na` and `Cl` count billions of film ions per meter of width, `pbar` is mol/m³ and `J_Na` and `J_Cl` are mean molar fluxes into the film in mol/(m² s).

Use a row with `step >= 0` to reconstruct spatial fields. The NPZ has seven times in `t` and seven states in `y`. Call `Device(n, W).fields(y[step], gate)` with the row's gate voltage in mV. Returned potentials are in V, concentrations in mol/m³, ion face fluxes in mol/(m² s), and hole current densities in A/m². Arrays are ordered z,x with increasing z toward the gate. The pulse impulse and near-contact fields are sensitive to grid resolution. A balance check alone cannot establish spatial convergence.
