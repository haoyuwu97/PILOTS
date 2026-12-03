"""Sharp lower bounds on passages between two disjoint cores from anonymous stocks."""
import argparse
import csv
import json
import math
from dataclasses import asdict, dataclass
from numbers import Integral, Real
from typing import Union


Quantity = Union[int, float]


@dataclass(frozen=True)
class PassageRecord:
    time: float
    segment: int
    to_first: Quantity
    to_second: Quantity
    last_first_low: Quantity
    last_first_high: Quantity


def _quantity(value, integer):
    if isinstance(value, bool) or not isinstance(value, Integral if integer else Real):
        raise ValueError("Stocks and total must be numbers of the chosen quantity kind")
    if value < 0 or (not isinstance(value, Integral) and not math.isfinite(value)):
        raise ValueError("Stocks and total must be finite and nonnegative")
    return int(value) if integer else float(value)


def iter_buffered_passages(frames, *, total, counts=True, max_gap=None):
    """Yield prefix minima for (time, first-core stock, second-core stock) records.

    Unobserved mass is in neither core. On each segment, a first visit by an
    initially buffered particle carries no passage. A return to a particle's
    most recent core also carries none. The two minima are jointly attainable.
    A gap strictly longer than max_gap starts a fresh segment. Cumulative
    totals include all completed segments. Use separate calls for distinct
    parents or whenever total, species, units or the core definitions change.
    """
    total = _quantity(total, counts)
    if max_gap is not None and (isinstance(max_gap, bool) or not isinstance(max_gap, Real)
                                or not math.isfinite(max_gap) or max_gap <= 0):
        raise ValueError("max_gap must be positive and finite")
    previous = None
    segment = 0
    to_first = to_second = 0 if counts else 0.0
    for time, first, second in frames:
        if isinstance(time, bool) or not isinstance(time, Real) or not math.isfinite(time):
            raise ValueError("Time must be finite")
        if previous is not None and time <= previous:
            raise ValueError("Time must increase strictly")
        first = _quantity(first, counts)
        second = _quantity(second, counts)
        if first + second > total:
            raise ValueError("The two disjoint stocks exceed the conserved total")
        upper = total - second
        if previous is None or (max_gap is not None and time - previous > max_gap):
            segment += 1
            low, high = first, upper
        elif first > high:
            to_first += first - high
            low = high = first
        elif upper < low:
            to_second += low - upper
            low = high = upper
        else:
            low, high = max(first, low), min(upper, high)
        previous = time
        yield PassageRecord(time, segment, to_first, to_second, low, high)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stocks", help="CSV containing time, first and second columns; one conserved cohort")
    parser.add_argument("--total", required=True)
    parser.add_argument("--unit", required=True, help="Count or extensive amount unit")
    parser.add_argument("--time-unit", required=True)
    parser.add_argument("--kind", choices=["count", "amount"], default="count")
    parser.add_argument("--max-gap", type=float)
    args = parser.parse_args(argv)
    read_quantity = int if args.kind == "count" else float
    with open(args.stocks, newline="") as stream:
        rows = csv.DictReader(stream)
        frames = ((float(r["time"]), read_quantity(r["first"]), read_quantity(r["second"])) for r in rows)
        for record in iter_buffered_passages(frames, total=read_quantity(args.total),
                                             counts=args.kind == "count", max_gap=args.max_gap):
            print(json.dumps(dict(asdict(record), unit=args.unit, time_unit=args.time_unit)))


if __name__ == "__main__":
    main()
