"""Paired finite-window summaries of assigned counts in two fixed-volume regions."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import sys

_NA = 6.02214076e23
_VOLUME_M3 = {"angstrom^3": 1e-30, "nm^3": 1e-27}
_LABELS = ("parent_id", "model_id", "protocol_id", "region")
_KEYS = set(_LABELS).union({
    "schema", "source_sha256", "time_unit", "volume_unit", "region_volume",
    "whole_volume", "total_counts", "frames",
})


def _check(ok, why):
    if not ok:
        raise ValueError(why)


def _name(value):
    return isinstance(value, str) and bool(value) and value.strip() == value


def _integer(value):
    return type(value) is int and 0 <= value < 2**63


def _number(value):
    return type(value) in (int, float) and abs(value) <= sys.float_info.max


def _object(pairs):
    obj = dict(pairs)
    _check(len(obj) == len(pairs), "duplicate key in input")
    return obj


def reduce_counts(spec, sample_size, *, step_stride=None):
    """Summarize assigned counts in one closed, fixed-volume system.

    Each observation has equal weight, including when sampling is irregular.
    Supply step_stride to require a regular step grid. See the Python README
    for the input schema, provenance assumptions and interpretation.
    """
    _check(isinstance(spec, dict) and spec.keys() == _KEYS, "wrong region count keys")
    _check(spec["schema"] == "pilotsio.region_counts.v1", "wrong input schema")
    for key in _LABELS:
        _check(_name(spec[key]), "missing or invalid " + key)
    digest = spec["source_sha256"]
    _check(_name(digest) and re.fullmatch("[0-9a-f]{64}", digest), "invalid SHA-256")
    vu = spec["volume_unit"]
    _check(_name(vu) and vu in _VOLUME_M3, "unknown volume unit")
    _check(spec["time_unit"] in ("fs", "ps", "ns"), "unknown time unit")
    whole, region = spec["whole_volume"], spec["region_volume"]
    _check(_number(whole) and _number(region) and 0 < region < whole,
           "require finite volumes with 0 < region < whole")
    scale = _NA * _VOLUME_M3[vu]
    vr, vc = region * scale, (whole - region) * scale
    _check(min(vr, vc) > 0, "volume underflow")

    totals = spec["total_counts"]
    _check(isinstance(totals, dict) and totals, "missing species inventory")
    for label, number in totals.items():
        _check(_name(label) and _integer(number) and number > 0, "invalid inventory")
    frames = spec["frames"]
    _check(isinstance(frames, list) and frames, "expected nonempty frame list")
    n = len(frames)
    _check(_integer(sample_size) and sample_size > 0 and n % sample_size == 0,
           "sample_size must be a positive integer dividing the frame count")
    _check(step_stride is None or (_integer(step_stride) and step_stride > 0),
           "step_stride must be a positive integer")
    steps, times = [], []
    for i, row in enumerate(frames):
        _check(isinstance(row, dict) and row.keys() == {"step", "time", "counts"},
               f"wrong keys in frame {i}")
        step, time, counts = row["step"], row["time"], row["counts"]
        _check(_integer(step) and _number(time), f"invalid step or time in frame {i}")
        if i:
            _check(step > steps[-1] and time > times[-1], f"unordered frame {i}")
            _check(step_stride is None or step - steps[-1] == step_stride,
                   f"unexpected step gap in frame {i}")
        steps.append(step)
        times.append(time)
        _check(isinstance(counts, dict) and counts.keys() == totals.keys(),
               f"wrong species in frame {i}")
        for label, number in counts.items():
            _check(_integer(number) and number <= totals[label],
                   f"invalid count of {label} in frame {i}")

    def summarize(design, sample, indices):
        r, c, ratios = {}, {}, {}
        for label, total in totals.items():
            nr = sum(frames[i]["counts"][label] for i in indices)
            nc = total * len(indices) - nr
            _check(nc > 0, f"empty complement for {label}, {design} sample {sample}")
            r[label] = (nr / len(indices)) / vr
            c[label] = (nc / len(indices)) / vc
            _check(c[label] > 0 and math.isfinite(c[label]), "complement out of range")
            ratios[label] = r[label] / c[label]
            _check(math.isfinite(ratios[label]) and (not nr or ratios[label] > 0),
                   "ratio out of range")
        return dict(design=design, sample=sample, start=indices.start,
                    stride=indices.step, count=len(indices), region_mol_m3=r,
                    complement_mol_m3=c, ratio=ratios)

    groups = n // sample_size
    samples = [summarize("full", 0, range(n))]
    for j in range(groups):
        samples.append(summarize("block", j, range(j*sample_size, (j+1)*sample_size)))
    for j in range(groups):
        samples.append(summarize("spread", j, range(j, n, groups)))
    raw = json.dumps(spec, sort_keys=True, separators=(",", ":"), allow_nan=False)
    out = {k: v for k, v in spec.items() if k != "frames"}
    out.update(schema="pilotsio.region_ratios.v1", total_counts=dict(totals),
               counts_sha256=hashlib.sha256(raw.encode()).hexdigest(),
               weighting="equal_observations", step_stride=step_stride,
               steps=steps, times=times, samples=samples)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--sample-size", required=True, type=int)
    parser.add_argument("--step-stride", type=int)
    args = parser.parse_args()
    try:
        spec = json.loads(args.input.read_text(encoding="utf-8"), object_pairs_hook=_object)
        data = reduce_counts(spec, args.sample_size, step_stride=args.step_stride)
        payload = json.dumps(data, allow_nan=False)
        with args.output.open("x", encoding="utf-8") as dest:
            dest.write(payload + "\n")
    except (OSError, ValueError) as err:
        parser.error(str(err))


if __name__ == "__main__":
    main()
