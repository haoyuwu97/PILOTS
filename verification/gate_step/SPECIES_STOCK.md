# Independent stationary ion stocks

The blocking two-domain reference accepts a separate conserved domain-mean molar concentration for each ion. A lateral contact fixes electronic potential and the film background initially balances the nominal hole reservoir. With unequal total cation and anion charge the Poisson solve induces compensating charge on the external electrodes. Additional material fixed charge or explicit solvent polarization would require a separate model.

```python
from stationary import solve

device, state, observables, fields = solve(
    24, 2.5, -30., 80., species_mean_mol_m3=[18., 11.]
)
```

Species order is Na followed by Cl. Units are mol/m³, applied voltages are mV and the common ion-entry offset is in thermal units. These concentrations define bulk inventories across both domains. Use volume-weighted means if mapping nonuniform source bins. The default scalar stock_multiplier remains available. Choose one inventory convention per call. Solving for a missing species (zero amount) sets its density to zero and returns None for its chemical-potential offset. For a present species the offset in na_mu_over_kT or cl_mu_over_kT is relative to the concentration scale supplied for that species.

Each ion has a spatially constant electrochemical potential at steady state and shares one through-interface flux at each face. Hole current may persist at nonzero drain bias. At convergence the checks include species inventories, zero ionic flux, local dynamics, and terminal-current balance. Hole concentration updates follow a logarithmic Newton step to maintain positivity at strong ionic imbalance. A steady-state gate displacement current is zero in this ideally blocking model.
