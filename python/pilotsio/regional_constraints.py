"""Reconstruct species depth profiles from observed regional stocks and centroids."""
from collections.abc import Mapping

import numpy as np

from .periodic_faces import _edges
from .profile_moments import reconstruct_region


def reconstruct_species(observations, *, edges_nm, region_edges_nm,
                        prior_concentration_mol_m3):
    """Reconstruct species in name-matched priors on the same complete cell grid.

    Each species supplies one record per region in increasing depth order.
    A record contains inventory_nmol_m2 and centroid_nm. Use None to enforce
    only the inventory. The returned arrays are cell averages in mol/m³.
    """
    edges = _edges(edges_nm, "edges_nm")
    regions = _edges(region_edges_nm, "region_edges_nm")
    if regions[0] != edges[0] or regions[-1] != edges[-1]:
        raise ValueError("regions must span the entire depth grid")
    cuts = np.searchsorted(edges, regions)
    if not np.array_equal(edges[cuts], regions):
        raise ValueError("region boundaries must coincide with cell edges")
    if not isinstance(observations, Mapping) or not observations:
        raise ValueError("expected observations by species")
    if not all(isinstance(s, str) and s.strip() for s in observations):
        raise ValueError("species names must be nonempty strings")
    if not isinstance(prior_concentration_mol_m3, Mapping) or observations.keys() != prior_concentration_mol_m3.keys():
        raise ValueError("observation and prior species must match exactly")

    output = {}
    for species, rows in observations.items():
        prior = np.asarray(prior_concentration_mol_m3[species])
        if prior.shape != (len(edges) - 1,) or not isinstance(rows, (list, tuple)) or len(rows) != len(cuts) - 1:
            raise ValueError(f"{species} needs one prior per cell and one observation per region")
        cells = []
        for row, lo, hi in zip(rows, cuts[:-1], cuts[1:]):
            if not isinstance(row, Mapping) or set(row) != {"inventory_nmol_m2", "centroid_nm"}:
                raise ValueError("expected inventory_nmol_m2 and centroid_nm for each region")
            cells.append(reconstruct_region(**row, edges_nm=edges[lo:hi + 1],
                                            prior_concentration_mol_m3=prior[lo:hi]))
        output[species] = np.concatenate(cells)
    return output


def main():
    import argparse
    import hashlib
    import json
    from pathlib import Path

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input", type=Path)
    ap.add_argument("--expected-sha256")
    args = ap.parse_args()
    raw = args.input.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if args.expected_sha256 is not None and digest != args.expected_sha256:
        ap.error("source SHA-256 mismatch")
    doc = json.loads(raw)
    try:
        if doc["schema"] != "pilotsio.region_constraints.v1":
            raise ValueError("unknown region constraints schema")
        if (doc["depth_unit"], doc["concentration_unit"], doc["inventory_unit"]) != ("nm", "mol/m3", "nmol/m2"):
            raise ValueError("expected nm, mol/m3 and nmol/m2 units")
        identity = {field: doc[field] for field in ("parent_id", "model_id", "protocol_id", "prior_id")}
        if not all(isinstance(v, str) and v.strip() for v in identity.values()):
            raise ValueError("provide nonempty source and prior identifiers")
        output = reconstruct_species(doc["observations"], edges_nm=doc["edges_nm"],
                                     region_edges_nm=doc["region_edges_nm"],
                                     prior_concentration_mol_m3=doc["prior_concentration_mol_m3"])
    except (KeyError, ValueError, TypeError) as exc:
        ap.error(str(exc))
    result = dict(schema="pilotsio.cell_profile.v1", source_sha256=digest, **identity,
                  depth_unit="nm", concentration_unit="mol/m3", edges_nm=doc["edges_nm"],
                  region_edges_nm=doc["region_edges_nm"],
                  concentration_mol_m3={name: values.tolist() for name, values in output.items()})
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    main()
