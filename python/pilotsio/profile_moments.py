"""Reduce nonnegative cell-average concentration to regional inventory and depth moments."""
import numpy as np

from .periodic_faces import _edges, _real


def _density_with_centroid(amount, centers, widths):
    """Reconstruct cell integrals with the observed first moment and width prior."""
    total = amount.sum()
    if total == 0 or centers.size == 1:
        return amount.copy()
    length = centers[-1] - centers[0]
    coordinate = (centers - centers[0]) / length
    probability = amount / total
    # Center from the nearer endpoint. Compute the small distance directly.
    reverse = probability @ coordinate > widths @ coordinate / widths.sum()
    if reverse:
        coordinate = (centers[-1] - centers) / length
    target = probability @ coordinate
    return _fit_counts(total, coordinate, target, widths)


def _fit_counts(total, coordinate, target, widths):
    if target == 0:
        out = np.zeros_like(widths)
        out[np.argmin(coordinate)] = total
        return out
    log_widths = np.log(widths)

    def probabilities(beta):
        with np.errstate(over="ignore", under="ignore"):
            log_weight = log_widths - beta * coordinate
            weight = np.exp(log_weight - log_weight.max())
        return weight / weight.sum()

    # The first moment decreases monotonically with tilt, with slope -variance.
    left, right = 0., 1.
    while probabilities(right) @ coordinate > target:
        left, right = right, right * 2.
        if not np.isfinite(right):
            raise ValueError("centroid cannot be resolved on this grid")
    for _ in range(96):
        mid = left + (right - left) * .5
        fit = probabilities(mid)
        mean = fit @ coordinate
        if mean == target or mid == left or mid == right:
            break
        if mean > target:
            left = mid
        else:
            right = mid
    return total * fit


def project_profile(concentration_mol_m3, *, edges_nm, region_edges_nm, retain="inventory_centroid"):
    """Return reconstructed cell-average concentrations on the original grid.

    The last dimension is the cell axis. Inputs may have any leading shape.
    All region edges must appear on the cell grid, including its endpoints.
    'inventory' preserves the integral in each region. 'inventory_centroid'
    additionally preserves its first depth moment using the piecewise-constant
    source convention. It maximizes discrete relative entropy with respect
    to physical cell widths. Empty regions remain empty. The integral of
    mol/m³ times nm is expressed numerically in nmol/m².
    """
    edges = _edges(edges_nm, "edges_nm")
    boundaries = _edges(region_edges_nm, "region_edges_nm")
    data = _real(concentration_mol_m3, "concentration_mol_m3")
    if data.ndim < 1 or data.shape[-1] != len(edges) - 1 or (data < 0).any():
        raise ValueError("provide one nonnegative concentration per cell")
    if retain not in ("inventory", "inventory_centroid"):
        raise ValueError("retain must be inventory or inventory_centroid")
    inds = np.searchsorted(edges, boundaries)
    if (boundaries[0] != edges[0] or boundaries[-1] != edges[-1]
            or not np.array_equal(edges[inds], boundaries)):
        raise ValueError("region boundaries must be cell edges covering the entire grid")
    widths = np.diff(edges)
    if not np.isfinite(widths).all() or not np.isfinite(edges[-1] - edges[0]):
        raise ValueError("depth widths must be finite and resolvable")
    flat = data.reshape((-1, len(widths)))
    reconstructed = np.empty_like(flat)
    for lo, hi in zip(inds[:-1], inds[1:]):
        w = widths[lo:hi]
        centers = (edges[lo:hi] - edges[lo]) + .5 * w
        if np.any(np.diff(centers) <= 0):
            raise ValueError("cell centers must be resolvable in each region")
        with np.errstate(over="ignore", under="ignore"):
            amount = flat[:, lo:hi] * w
            total = amount.sum(axis=1)
        if not np.isfinite(total).all() or np.any((flat[:, lo:hi] > 0) & (amount == 0)):
            raise ValueError("regional inventory cannot be represented")
        if retain == "inventory":
            reconstructed[:, lo:hi] = (total / w.sum())[:, None]
        else:
            for row, source in enumerate(amount):
                reconstructed[row, lo:hi] = _density_with_centroid(source, centers, w) / w
    if not np.isfinite(reconstructed).all():
        raise ValueError("reconstructed concentration cannot be represented")
    return reconstructed.reshape(data.shape)


def reconstruct_region(inventory_nmol_m2, centroid_nm, *, edges_nm):
    """Reconstruct from two measured numbers on a region's target cells.

    The centroid uses absolute coordinates in nm, with piecewise-constant
    concentration in each cell. For a missing centroid (None), return a
    uniform concentration. Empty stock requires a missing centroid.
    A specified centroid beyond the hull of target centers is infeasible.
    """
    edges = _edges(edges_nm, "edges_nm")
    total = _real(inventory_nmol_m2, "inventory_nmol_m2")
    if total.ndim or total < 0:
        raise ValueError("inventory_nmol_m2 must be a nonnegative scalar")
    w = np.diff(edges)
    length = edges[-1] - edges[0]
    if not np.isfinite(length):
        raise ValueError("region width is unresolvable")
    x = edges[:-1] + .5*w
    if not np.isfinite(x).all() or np.any(np.diff(x) <= 0):
        raise ValueError("cell centers are unresolvable")
    if centroid_nm is None:
        result = np.full(w.shape, float(total)/length)
    else:
        depth = _real(centroid_nm, "centroid_nm")
        if depth.ndim or total == 0 or depth < x[0] or depth > x[-1]:
            raise ValueError("centroid requires positive inventory and lies on the target center hull")
        if w.size == 1:
            result = np.asarray([total/w[0]])
        else:
            span = x[-1]-x[0]
            coord = (x-x[0])/span
            target = (depth-x[0])/span
            if target > (w/w.sum()) @ coord:
                coord = (x[-1]-x)/span
                target = (x[-1]-depth)/span
            result = _fit_counts(float(total),coord,float(target),w)/w
    if not np.isfinite(result).all() or not np.isclose((result*w).sum(), total, rtol=1e-12, atol=0):
        raise ValueError("reconstructed concentration cannot represent this inventory")
    return result


def main():
    import argparse
    import hashlib
    import json
    from pathlib import Path

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input", type=Path, help="pilotsio.cell_profile.v1 JSON file")
    ap.add_argument("--retain", choices=("inventory","inventory_centroid"), default="inventory_centroid")
    ap.add_argument("--expected-sha256", help="expected digest of the original JSON file bytes")
    args = ap.parse_args()
    raw = args.input.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if args.expected_sha256 is not None and digest != args.expected_sha256:
        ap.error("source SHA-256 mismatch")
    doc = json.loads(raw)
    if doc.get("schema") != "pilotsio.cell_profile.v1":
        ap.error("expected pilotsio.cell_profile.v1")
    if doc.get("depth_unit") != "nm" or doc.get("concentration_unit") != "mol/m3":
        ap.error("expected explicit nm and mol/m3 units")
    identity = {field:doc.get(field) for field in ("parent_id","model_id","protocol_id")}
    if not all(isinstance(v,str) and v.strip() for v in identity.values()):
        ap.error("expected nonempty parent_id, model_id and protocol_id")
    species = doc.get("concentration_mol_m3")
    if not isinstance(species,dict) or not species or not all(isinstance(s,str) and s.strip() for s in species):
        ap.error("provide concentration_mol_m3 by species name")
    edges = _edges(doc["edges_nm"], "edges_nm")
    regions = _edges(doc["region_edges_nm"], "region_edges_nm")
    concentrations, summaries = {}, {}
    for key, row in species.items():
        values = _real(row, "concentration_mol_m3")
        if values.ndim != 1:
            ap.error("expected one concentration row per named species")
        fit = project_profile(values, edges_nm=edges, region_edges_nm=regions, retain=args.retain)
        concentrations[key] = fit.tolist()
        summaries[key] = []
        indices = np.searchsorted(edges,regions)
        for lo, hi in zip(indices[:-1],indices[1:]):
            w = np.diff(edges[lo:hi+1])
            count = values[lo:hi]*w
            mass = count.sum()
            x = edges[lo:hi]+.5*w
            centroid = None if mass == 0 else float(x[0] + (count/mass) @ (x-x[0]))
            summaries[key].append(dict(inventory_nmol_m2=float(mass),observed_centroid_nm=centroid))
    print(json.dumps(dict(schema="pilotsio.regional_profile.v1",source_sha256=digest,
                          **identity,retain=args.retain,depth_unit="nm",concentration_unit="mol/m3",
                          edges_nm=edges.tolist(),region_edges_nm=regions.tolist(),
                          observations=summaries,concentration_mol_m3=concentrations),allow_nan=False))


if __name__ == "__main__":
    main()
