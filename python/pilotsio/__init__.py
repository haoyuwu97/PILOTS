"""pilotsio: Pure-Python wrapper for the PILOTS runner.

This package intentionally keeps a strict separation:

- `pilots` (C++): compute engine (CLI executable)
- `pilotsio` (Python): configurations, trajectory writing, subprocess execution and results

The stable machine-readable contract is `results.json`.
"""

from .config import PilotsConfig
from .frames import TrajectoryFrame, write_frameset
from .runner import run, validate, find_pilots_binary
from .results import PilotsResults

__all__ = [
    "PilotsConfig",
    "PilotsResults",
    "TrajectoryFrame",
    "write_frameset",
    "run",
    "validate",
    "find_pilots_binary",
]
