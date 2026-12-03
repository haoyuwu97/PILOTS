# Depth histograms at the two faces of a periodic slab

A centered periodic slab has a positive and a negative depth direction. Both faces occupy the same lateral cross-section. The function below preserves their measured inventories separately, even when the two species and the two faces have different populations. It works on cell-integrated counts for a single frame or any stack of signals with the same box and center. When the center moves, project each frame with its own center first, then average the paired profiles in time.

```python
from pilotsio.periodic_faces import split_periodic_counts, counts_to_mol_m3

# Illustrative counts on a 4 nm periodic interval with irregular bins.
faces = split_periodic_counts([2, 6, 4], cell_edges=[-1, 0, 2, 3],
                             center=0, radial_edges=[0, 1, 2])
assert faces.negative.tolist() == [2., 4.]
assert faces.positive.tolist() == [3., 3.]
negative = counts_to_mol_m3(faces.negative, area_nm2=25, device_edges_nm=[0, 2, 6])
positive = counts_to_mol_m3(faces.positive, area_nm2=25, device_edges_nm=[0, 2, 6])
```

The source and radial edge arrays share a length unit and span one period and half a period, respectively. On either face the output order starts at the given center and moves outward. The algorithm integrates a uniform density within each source bin using the actual overlapping interval lengths. A source bin crossed by an output boundary can therefore contribute fractional counts. Aggregate bins cannot reveal the true position of a particle inside that bin. This module accepts a known plane normal and a histogram on a periodic physical depth coordinate. It does not infer a slab center, a triclinic projected area, a chemical interface or an independent molecular history.

Each result already contains the count of its own side. Supply the cross-sectional area once when converting that side to mol/m³. Supplying two physical device edges per cell via a shared edge array permits stretching the depth coordinate while preserving moles per unit area. An average of the two outputs describes a pooled initialization. Nonlinear responses computed separately for the two sides may differ from the response to that pooled initialization.

## Signed partial charges

For atoms with coordinates and partial charges, the exact position determines its cell. For a pre-binned charge histogram, geometric overlap determines the part of each source cell assigned to a target cell. Use integrated elementary-charge units on the source grid. If input is charge density, first integrate over each source volume in consistent units.

```python
from pilotsio.partial_charges import bin_periodic_site_charges, charge_to_coulomb_m3

# One chemical family in an illustrative periodic box.
faces = bin_periodic_site_charges([0.5, 1.5, -1.0], [-0.2, +0.4, -0.3],
                                 period_edges=[-2, 2], center=0, radial_edges=[0, 1, 2])
rho = charge_to_coulomb_m3(faces.positive, area_nm2=36, device_edges_nm=[0, 4, 12])
```

Select each family and its coordinates from the same frame. Sites at the splitting plane go on the positive side. Sites at the periodic antipode go on the negative side. Each interior radial edge belongs to the next outward cell. Both spatial directions start at the plane. For a histogram, use `split_periodic_charge(charge_e, cell_edges=..., center=..., radial_edges=...)`; leading axes can carry chemical families that share the same grid. Each face retains its sign and its own area-normalized inventory. The sum of volume density times device-cell thickness has units C/m². Mapping material charge into a model's immobile background or dielectric response is a separate physical assumption.
