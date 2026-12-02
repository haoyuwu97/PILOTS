# Electrode charge under an ideal gate step

This optional numerical reference is separate from PILOTS core and its Python installation. It requires no molecular data. It can test an instantaneous, state-independent component of the downstream device charge balance when paired profiles are used for initialization.

Run in a fresh copy of this directory with a current Node.js and Python with NumPy and Matplotlib. These commands generate a numerical table, cell voltages, and plots. Running the example again overwrites the named outputs.

```sh
node step.cjs > jump.json
python plot.py jump.json
```

The JavaScript numerical kernels were executed on V8. An independent cell-by-cell finite-volume calculation was used to check the potential field, electrode charge and film mean. Python plotting and execution under Node.js require separate verification. No inference about the accuracy of another solver follows without a matched comparison.

## What to compare

Evaluate the electrostatic solution on both sides of a voltage change with identical concentrations, carrier densities and boundary masks. Subtract pre-step from post-step. The gate spans the top, source and drain span the left and right sides of the lower layer, all other faces have zero normal displacement. The interface has continuous voltage and normal displacement. Both layers have linear, voltage-independent dielectric coefficients. Mobile carrier distributions can be arbitrary if they coincide in both solves. They cancel from the difference of the two Poisson equations. Therefore the map solves a Laplace problem for the voltage increment. Negating the step negates the map and all three electrode charge changes.

Dimensions L, tf and tb are in nm, ef and eb are relative permittivities, and mV is the gate jump. Coordinates run left to right and bottom to top. The API solve(n,L,tf,tb,ef,eb,mV,true) returns a map in z,x order at cell centers in mV. Each layer has n/2 rows regardless of thickness. The normalized solution is a gate weighting potential. Density-dependent or nonlinear permittivity, contact impedance and a finite voltage rise time require their own checks.

qG, qS and qD are electrode charge increments in pC/m of out-of-plane width. Their sum is the kcl column. vF is the mean voltage increment in the film in mV. F1, F2 and F3 give the fraction of induced drain charge in the contact segments nearest the interface at one eighth, a quarter and half the film thickness. A partial cell contributes in proportion to contact length.

With outward-positive currents, the integrated displacement impulse on each terminal is minus its electrode charge increment. There is no Faradaic transfer. Terminal charge budgets and signals over a finite time bin additionally include carrier redistribution and possible contact conduction. Compare the impulse before combining these contributions. It would be incorrect to identify qD as drain conduction or to assign its mesh dependence to the molecular model.

## Discrete method

The interface voltage unknown has one value per lateral cell. Extend film voltages oddly and electrolyte voltages evenly across the vertical boundaries. For mode k on the reflected grid the vertical difference equation has exponent `a = 2 asinh(dz/dx sin(pi k/(2n)))`. With M rows per layer the normal flux per unit interface voltage has symbol `2 e tanh(a/2) tanh(Ma)/dz` for film and `2 e tanh(a/2) coth(Ma)/dz` for electrolyte, omitting the common vacuum permittivity. Zero modes are handled by their limits. Voltage continuity is imposed by sharing the interface value. The sum of both flux operators determines this value by preconditioned conjugate gradients. The nearest cell across an external Dirichlet face lies half a mesh step away. Harmonic interface coupling is recovered by eliminating the shared interface voltage.

Integral-only evaluations use linear storage, even for large equivalent square grids. Field arrays are materialized only up to 256 cells per axis. These high-resolution calculations concern a continuum limit, without assigning physical meaning to subatomic grid spacing. At the electrode endpoint, separated solutions in the two adjacent right-angle sectors have radial exponent lambda, with `tan(pi lambda/2)^2 = ef/eb`. This mixed boundary can concentrate charge and slow integrated-charge convergence even with accurate global charge balance.

## Applying the reference to PILOTS time series

An optional helper projects ion populations that are uniform in x
onto the electrostatic gate. Supply the same grid as used for the
profile, the device-wide species mean in mol/m³ and the conserved
species count in the original molecular box. Compute the weights
separately for each ion with its own normalization. Example for an
arbitrary stock of 10 mol/m³ represented by 20 ions on 24 cells

```sh
node weights.cjs 24 10 20 > weights.json
```

The layers correspond to increasing z. In an equal-layer device with n
cells in depth, convert the concentration of cell j to an equivalent
count as `c[j] * inventory / (n * meanMolM3)` for a nonzero stock.
For unequal cell heights use the cell volume fraction instead of 1/n.
Multiply the layer weights by the signed valence and dot with the
change in cell counts. Sum all species to give the change in electrode
charge at fixed electrode voltages. This applies to changes in ion
positions with identical hole distributions. It follows from symmetry
of the Poisson matrix. It concerns the preexisting polarization of
the gate, a different quantity from the gate step response itself.

For two normalized profiles in a layer, the difference of their
mean weights is bounded by the weight range. If their centroids
also agree, the same result holds with the endpoint chord subtracted
from the weights, since the mean of any linear term is unchanged.
Multiply each bound by the layer count and absolute valence and sum
over layers and species. This deterministic bound does not require
independent samples, but the x-uniformity assumption matters. In the
upper rectangle, insulating lateral walls force the lateral mean
of the weighting potential to vary linearly with height. The count
and first moment therefore suffice there. The argument does not cover
finite-time transport or rearrangements across the interface.
