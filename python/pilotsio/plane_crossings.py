"""Identity-resolved winding across an oriented periodic plane and its surrounding band."""
from numbers import Integral
from typing import NamedTuple

import numpy as np

from .periodic_faces import _real


class PlaneFrame(NamedTuple):
    """Particle and plane coordinates along one consistently oriented periodic axis."""
    ids: object
    fractions: object
    images: object
    plane_fraction: float
    plane_image: int


class PlaneCrossings(NamedTuple):
    """Signed counts in the first frame's ID order; positive points along the axis."""
    ids: np.ndarray
    net: np.ndarray
    full_band: np.ndarray


def _ints(values, name):
    data = np.asarray(values)
    if data.ndim != 1 or data.dtype.kind not in "iu":
        raise ValueError(f"{name} must be a vector of integers")
    if data.dtype.kind == "u" and np.any(data > np.uint64(np.iinfo(np.int64).max)):
        raise ValueError(f"{name} exceeds signed 64-bit range")
    return data.astype(np.int64, copy=False)


def _frame(f):
    ids = _ints(f.ids, "ids")
    images = _ints(f.images, "particle images")
    frac = _real(f.fractions, "wrapped fractions")
    plane = _real(f.plane_fraction, "wrapped plane fraction")
    if not len(ids) or len(np.unique(ids)) != len(ids):
        raise ValueError("particle IDs must be nonempty and unique")
    if images.shape != ids.shape or frac.shape != ids.shape:
        raise ValueError("supply a wrapped fraction and image for every particle ID")
    if plane.ndim != 0 or not 0 <= plane < 1 or np.any((frac < 0) | (frac >= 1)):
        raise ValueError("wrapped particle and plane fractions must be in [0,1)")
    if not isinstance(f.plane_image, Integral) or isinstance(f.plane_image, bool):
        raise ValueError("supply the integer image of the moving or fixed plane")
    # Keep potentially large image lifts exact until the final per-interval counts.
    return ids, frac - float(plane), images.astype(object) - int(f.plane_image)


def periodic_plane_crossings(start, end, *, half_width):
    """Return exact net winding and a conservative number of complete band traversals.

    Supply PlaneFrame observations from one trajectory, in a common lattice
    coordinate and image convention. Wrapped fractions lie in [0,1); images
    are required even for a fixed plane. half_width is in fractions of the
    period, in [0,0.5). A physical band width requires a known period.
    Particle order may change. The ID sets must match exactly.

    For relative lifted endpoints l <= h, a full traversal is certain for each
    integer plane k satisfying l + half_width < k <= h - half_width.
    Reversing the endpoints reverses the sign. Zero width yields the ordinary
    floor difference. Recrossings and residence times between observations
    remain unresolved. A moving plane measures transfer relative to its motion.
    """
    width = _real(half_width, "band half-width")
    if width.ndim != 0 or not 0 <= width < 0.5:
        raise ValueError("band half-width must be a scalar in [0,0.5)")
    w = float(width)
    ia, fa, ma = _frame(start)
    ib, fb, mb = _frame(end)
    if len(ia) != len(ib):
        raise ValueError("particle ID sets differ")
    oa, ob = np.argsort(ia), np.argsort(ib)
    if not np.array_equal(ia[oa], ib[ob]):
        raise ValueError("particle ID sets differ")
    align = np.empty_like(oa)
    align[oa] = ob
    end_fraction = fb[align]
    delta_image = mb[align] - ma
    def floors(x):
        return np.floor(x).astype(np.int64)
    net = delta_image + (floors(end_fraction) - floors(fa))
    forward = delta_image + (floors(end_fraction - w) - floors(fa + w))
    reverse = -delta_image + (floors(fa - w) - floors(end_fraction + w))
    complete = np.maximum(forward, 0) - np.maximum(reverse, 0)
    try:
        return PlaneCrossings(ia.copy(), net.astype(np.int64), complete.astype(np.int64))
    except OverflowError as exc:
        raise ValueError("crossing count exceeds signed 64-bit range") from exc


def main():
    import argparse
    import json
    from pathlib import Path

    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("start", type=Path, help="JSON object containing the fields of PlaneFrame")
    cli.add_argument("end", type=Path, help="JSON object containing the fields of PlaneFrame")
    cli.add_argument("--half-width", required=True, type=float, help="band half-width in periods")
    args = cli.parse_args()
    try:
        frames = [PlaneFrame(**json.loads(p.read_text())) for p in [args.start, args.end]]
        result = periodic_plane_crossings(*frames, half_width=args.half_width)
    except (OSError, ValueError, TypeError) as exc:
        cli.error(str(exc))
    print(json.dumps({key: values.tolist() for key, values in result._asdict().items()}))


if __name__ == "__main__":
    main()
