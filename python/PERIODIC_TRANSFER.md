# Conservative transfer along a periodic measurement axis

`pilotsio.periodic_transfer.periodic_cell_averages` takes the average of a periodic, piecewise-constant source over each target interval. Signed charge densities, nonnegative concentrations and stacks with arbitrary leading species, depth or sample axes are supported. The final axis enumerates lateral cells. Supply strictly increasing interval edges and a common length unit, for example nm. The source period is the span of the input edges. Positive `phase` samples the source at `target_position + phase`.

```python
from pilotsio.periodic_transfer import periodic_cell_averages

concentration = periodic_cell_averages(
    [2., 4.], source_edges=[0., 1., 3.],
    target_edges=[0., 1.5, 3.5, 6.], phase=0.75,
)
```

Each output is a cell average in the original density units. For counts per bin first divide each count by that bin's physical volume. Multiplying mapped intensities by their target volume gives target inventories. If the target spans an integer number of source periods, the integral equals that multiple of the original integral for any phase. Partial periods sample the part actually covered. Tiling assumes periodic continuation of the observed pattern and adds no independent samples. A spatially uniform source yields that same source on any covered interval.
