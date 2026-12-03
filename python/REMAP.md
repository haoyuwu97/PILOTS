# Remap a measured concentration profile to a different two-layer geometry

`pilotsio.remap.remap_profile` takes the versioned cell-average concentration profile emitted by `pilotsio.layers.project`. It returns piecewise-constant molar concentrations on two new plane-parallel grids, preserving the area-integrated material amount in each species and layer. One call maps both species at the same sampling window. The operation assumes a fixed in-plane area and affine stretching inside each material along the increasing depth axis.

```python
import hashlib
import json
from pathlib import Path
from pilotsio.remap import remap_profile

raw = Path("layer-profile.json").read_bytes()  # Canonical layers CLI output.
profile = json.loads(raw)
mapped = remap_profile(profile,
    profile_sha256=hashlib.sha256(raw).hexdigest(),
    expected_identity={"parent_id":"parent-1", "model_id":"material-A",
                       "protocol_id":"equilibrated", "species":["cation","anion"]},
    target_edges_nm={"film":[0, 1, 3, 6], "bath":[6, 9, 15, 24]})
film_stock = mapped["areal_mol_m2"]["cation"]["film"]
```

Supply expected identities and ordered species independently from the consumer's configuration. The two target names must match the source layer names. Arrays use increasing depth in nm and concentrations in mol/m³. The source file's canonical digest distinguishes histories and model inputs. For an in-memory projection, compute its SHA-256 from UTF-8 JSON using `sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False` and one final newline.

The original and target layers can have different thicknesses and nonuniform cell sizes. Each source cell contributes an amount proportional to its overlap with a target cell in the normalized layer coordinate. The target concentration is the contributed amount per area divided by the target thickness. A contracted region can therefore have a larger concentration. Changing the total stack thickness at fixed inventories also changes the whole-stack mean concentration. The output records source and target boundaries, source digests, material/time/species identity, and the two per-species areal inventories in mol/m².

Both layers must be complete. Their target intervals must share exactly one boundary. Missing or extra regions, gaps, overlaps, reversed edges, unsupported units, invalid identities, nonfinite or negative concentrations and inconsistent sampling support raise an error. The API supports complete source-to-target layer maps. Partial cropping, supplying new ion inventory outside an observed region and a fixed-penetration-depth model require separate data or an explicit physical prescription.
