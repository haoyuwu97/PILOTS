# Preserve regional ion inventory and optionally penetration depth

Install the histogram extra for NumPy support. `pilotsio.depth_bins` accepts the
cell-average molar concentration of one species on a strictly increasing depth
axis in nm. It integrates consecutive mesh cells into selected measurement regions.
The result stores amount per area in mol/m² and optional centroids in nm from
each region's left edge. A zero amount has no centroid. Apply the same cuts to
simultaneously observed species to keep their sampling support aligned.

```python
from pilotsio.depth_bins import observe, reconstruct

sample = observe(
    [1., 4., 0., 5.],
    cell_edges_nm=[0., 1., 3., 7., 9.],
    cut_indices=[0, 2, 4],
    with_centroid=True,
)
concentration = reconstruct(sample)
```

The cuts include the first and final mesh edge. Include each physical material
interface among the cuts when its inventory must be preserved. Amount alone
gives a spatially uniform concentration inside each region. When the centroid
is supplied, the reconstruction maximizes relative entropy of cell amounts
with a reference distribution proportional to cell width. This measure
preserves a uniform physical concentration on unequal cells. The mean uses
cell centers and exact within-cell integrals for the supplied piecewise
constant profile. Keep the upstream species, trajectory, units, sampling
window and source identity with this numerical observation when saving
a versioned molecular dataset. Existing readers, per-layer moment functions
and remapping interfaces retain their published APIs.

## Resolve the spatial support of a particle histogram

`count_window_bounds(counts, cell_edges_nm=edges, window_nm=[a, b])`
accepts integer site counts with depth on the last axis. A measurement window
can cut through source bins. The lower endpoint counts only fully enclosed
bins, and the upper endpoint also counts every site in the partially enclosed
bins. For example, counts `[2, 5, 3]` on edges `[0, 1, 3, 4]` nm allow
2–7 sites in `[0, 2)` nm. Moving the right edge to 3 nm gives exactly 7.
The endpoints are feasible assignments of unobserved positions for the chosen
window. They express bin resolution, not finite-time sampling uncertainty.
For adjacent windows, both endpoints must respect the same total stock.
