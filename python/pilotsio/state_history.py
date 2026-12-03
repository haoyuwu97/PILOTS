"""Observed state sequences of an identified population at three consecutive samples."""

import argparse
from collections import Counter, deque
from dataclasses import asdict, dataclass
import json
from pathlib import Path
from typing import Sequence

from .frames import _token
from .sampling import _integer


@dataclass(frozen=True)
class StateFrame:
    """One sampled trajectory: an integer time, particle IDs and assigned states."""
    history_id: str
    tick: int
    ids: Sequence[int]
    states: Sequence[str]


@dataclass(frozen=True)
class SequenceCount:
    previous: str
    middle: str
    following: str
    count: int


@dataclass(frozen=True)
class StateTriple:
    history_id: str
    tick_unit: str
    ticks: tuple
    gaps: tuple
    cohort_size: int
    counts: tuple


def _membership(frame):
    if len(frame.ids) != len(frame.states) or not len(frame.ids):
        raise ValueError("supply one state for every member of a nonempty cohort")
    if isinstance(frame.states, (str, bytes)):
        raise ValueError("states must be a sequence of labels")
    states_by_id = {}
    for value, state in zip(frame.ids, frame.states):
        particle = _integer(value, "particle ID")
        if particle in states_by_id:
            raise ValueError(f"duplicate particle ID {particle}")
        states_by_id[particle] = _token(state, "state")
    return states_by_id


def iter_state_triples(frames, *, tick_unit):
    """Yield sparse counts for each consecutive three observed frames of one history.

    Counts are aligned by integer particle ID, independent of row order. Times
    are strictly increasing integer ticks with one explicitly supplied unit.
    Every frame must describe the same identified population. For any given
    middle state, conditioning on a previous state requires its observed count
    as denominator. Unobserved combinations have count zero. A zero denominator
    provides no estimate. Repeated labels concern endpoints, not uninterrupted
    residence. Adjacent triples share frames and may be statistically dependent.
    """
    _token(tick_unit, "tick unit")
    window = deque(maxlen=3)
    history = None
    for frame in frames:
        label = _token(frame.history_id, "history ID")
        tick = _integer(frame.tick, "observation tick")
        states = _membership(frame)
        if window:
            last_tick, last_states = window[-1]
            if label != history:
                raise ValueError("all frames must belong to the same history")
            if tick <= last_tick:
                raise ValueError("observation ticks must strictly increase")
            if states.keys() != last_states.keys():
                raise ValueError("particle ID sets differ")
        history = label
        window.append((tick, states))
        if len(window) == 3:
            (t0, start), (t1, middle), (t2, end) = window
            counts = Counter((start[i], middle[i], end[i]) for i in start)
            result = tuple(SequenceCount(*key, counts[key]) for key in sorted(counts))
            yield StateTriple(history, tick_unit, (t0, t1, t2), (t1 - t0, t2 - t1),
                              len(start), result)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("frames", type=Path, help="one StateFrame JSON object per line")
    cli.add_argument("--tick-unit", required=True, help="time unit for the integer ticks")
    args = cli.parse_args()
    try:
        with args.frames.open(encoding="utf8") as stream:
            frames = (StateFrame(**json.loads(line)) for line in stream)
            for result in iter_state_triples(frames, tick_unit=args.tick_unit):
                print(json.dumps(asdict(result)))
    except (OSError, TypeError, ValueError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
