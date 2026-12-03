# Layer inventory and depth centroid

Install the optional NumPy dependency from the Python package directory with
`python -m pip install ".[histograms]"`. Run
`python -m unittest discover -s tests -p test_moments.py`.

```python
from pilotsio.moments import reconstruct, summarize

inventory, depth_nm = summarize([0, 3.5, 1.5, 0], width_nm=8)
counts = reconstruct(inventory, depth_nm, cells=8, width_nm=8)
```

Call once per species, layer, parent and time block. Keep their identifiers
and joint sample indices when passing independently predicted moments.
Counts are particles per cell, possibly fractional. For molar concentration
in mol/m³, multiply by cell volume in m³ and 6.02214076e23 particles/mol.
Use the output volume for the inverse conversion. Set width_nm to the full
layer depth. Ordered equal cells have local centers (i + 1/2) width_nm / n
measured from the first edge. Subtract that edge from global coordinates.
Reversing the order maps depth d to width_nm − d.

Given a positive inventory N and an interior centroid d, maximizing discrete
entropy over normalized cell weights yields counts proportional to exp(b i).
Bisection determines b from the mean cell index. The solution is positive in
exact arithmetic. Extreme tails can underflow in float64. At either extreme
center all mass occupies that cell. An empty layer requires (0, None).
Predictions outside the center hull are rejected, including on a coarser mesh.

The map discards higher moments and cannot resolve multiple peaks from two
numbers. It assumes equal cell volumes. It does not estimate sampling noise,
an equilibrium energy, or a transfer rate.
