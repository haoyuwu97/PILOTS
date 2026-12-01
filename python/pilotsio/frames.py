"""Stream engine-neutral, fully periodic trajectories into PILOTS_FRAMESET 1."""

from collections.abc import Iterable, Mapping, Sequence, Sized
from dataclasses import dataclass
import math
from numbers import Integral, Real
import os
from pathlib import Path
import tempfile
from typing import TextIO, Union


_I64_MAX = (1 << 63) - 1
_I32_MAX = (1 << 31) - 1


@dataclass
class TrajectoryFrame:
    """One snapshot with true restricted cell bounds and unwrapped Cartesian atoms.

    Box order is xlo, xhi, ylo, yhi, zlo, zhi, xy, xz, yz. Each atom supplies
    id, type and xu, yu, zu. When include_molecule_ids is true, insert mol
    after type. Box and position values use the same declared length unit.
    """

    step: int
    box: Sequence[float]
    atoms: Iterable[Sequence[Real]]


def _integer(value: int, field: str, low: int, high: int) -> int:
    if isinstance(value, bool) or not isinstance(value, Integral):
        raise ValueError(f"{field} must be an integer")
    value = int(value)
    if not low <= value <= high:
        raise ValueError(f"{field} must be in [{low}, {high}]")
    return value


def _number(value: Real, field: str, scale: float = 1.0) -> float:
    if isinstance(value, bool) or not isinstance(value, Real):
        raise ValueError(f"{field} must be a real number")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{field} exceeds the floating-point range") from exc
    if not math.isfinite(number * scale):
        raise ValueError(f"{field} exceeds the finite range at the requested scale")
    return number


def _token(value: str, field: str) -> str:
    if (not isinstance(value, str) or not value or not value.isascii()
            or not value.isprintable() or any(c.isspace() for c in value)):
        raise ValueError(f"{field} must be a single printable ASCII token")
    return value


def _check_species(species: Mapping[int, str]) -> dict[int, str]:
    if not isinstance(species, Mapping) or not species:
        raise ValueError("species must map positive integer types to labels")
    checked = {_integer(key, "species type", 1, _I32_MAX): _token(label, "species label")
               for key, label in species.items()}
    if len(set(checked.values())) != len(checked):
        raise ValueError("species labels must be unique")
    return checked


def _box(values: Sequence[float], scale: float) -> list[float]:
    box = [_number(v, "box value", scale) for v in values]
    if len(box) != 9:
        raise ValueError("box must have six true bounds and three tilt factors")
    for axis in (0, 2, 4):
        length = box[axis + 1] * scale - box[axis] * scale
        if not length > 0 or not math.isfinite(length):
            raise ValueError("box lengths in angstrom must be positive and finite")
    return box


def _write_trajectory(stream: TextIO, frames: Iterable[TrajectoryFrame],
                      species: dict[int, str], with_mol: bool, scale: float) -> None:
    first_step = None
    previous_step = None
    identity = {}
    first_frame = True
    for frame in frames:
        step = _integer(frame.step, "step", -_I64_MAX - 1, _I64_MAX)
        if first_frame:
            first_step = step
        elif step <= previous_step:
            raise ValueError(f"steps must increase strictly: {previous_step} then {step}")
        if step - first_step > _I64_MAX:
            raise ValueError("trajectory timestep span exceeds the signed 64-bit range")

        box = _box(frame.box, scale)
        # An unsized producer needs buffering for its frame count. Snapshot
        # each row so producers may reuse a mutable array between yields.
        atoms = frame.atoms if isinstance(frame.atoms, Sized) else [tuple(row) for row in frame.atoms]
        count = len(atoms)
        if count == 0 or (not first_frame and count != len(identity)):
            raise ValueError(f"step {step}: expected a nonempty, fixed atom population")
        stream.write(f"FRAME {step} {count}\n")
        stream.write("BOX " + " ".join(map(repr, box)) + "\n")

        seen = set()
        for row in atoms:
            if len(row) != (6 if with_mol else 5):
                raise ValueError(f"step {step}: atom row disagrees with declared columns")
            atom_id = _integer(row[0], "atom ID", 1, _I64_MAX)
            atom_type = _integer(row[1], "atom type", 1, _I32_MAX)
            if atom_type not in species:
                raise ValueError(f"step {step}: undeclared atom type {atom_type}")
            mol = _integer(row[2], "molecule ID", 0, _I64_MAX) if with_mol else None
            if atom_id in seen:
                raise ValueError(f"step {step}: duplicate atom ID {atom_id}")
            seen.add(atom_id)
            if first_frame:
                identity[atom_id] = (atom_type, mol)
            elif identity.get(atom_id) != (atom_type, mol):
                raise ValueError(f"step {step}: atom ID {atom_id} changed identity")
            coords = [_number(v, "coordinate", scale) for v in row[-3:]]
            ids = f"{atom_id} {atom_type}" if mol is None else f"{atom_id} {atom_type} {mol}"
            stream.write(ids + " " + " ".join(map(repr, coords)) + "\n")
        if len(seen) != count:
            raise ValueError(f"step {step}: declared atom count disagrees with rows written")
        first_frame = False
        previous_step = step
    if first_frame:
        raise ValueError("trajectory must contain at least one frame")


def write_frameset(path: Union[str, os.PathLike], frames: Iterable[TrajectoryFrame], *,
                   length_unit: str, step_seconds: float, model_id: str, parent_id: str,
                   protocol_id: str, species: Mapping[int, str],
                   include_molecule_ids: bool = False) -> None:
    """Atomically write a fully periodic trajectory in angstrom or nm.

    Frames may be generated lazily and rows may be reordered between frames.
    Integer atom identities, types and optional molecule memberships are fixed
    across the file. The input producer supplies unwrapped positions. The C++
    reader converts lengths to angstrom and uses step_seconds for the time
    scale. The destination is replaced only after all frames have been written.
    """
    if length_unit not in ("angstrom", "nm"):
        raise ValueError("length_unit must be angstrom or nm")
    if not isinstance(include_molecule_ids, bool):
        raise ValueError("include_molecule_ids must be a boolean")
    dt = _number(step_seconds, "step_seconds")
    if dt <= 0:
        raise ValueError("step_seconds must be positive")
    labels = _check_species(species)
    header = [
        "PILOTS_FRAMESET 1", f"length_unit {length_unit}", f"step_seconds {dt!r}",
        f"model_id {_token(model_id, 'model_id')}", f"parent_id {_token(parent_id, 'parent_id')}",
        f"protocol_id {_token(protocol_id, 'protocol_id')}", "coordinates unwrapped_cartesian",
        "pbc xyz", f"species {len(labels)}",
    ]
    header.extend(f"TYPE {key} {labels[key]}" for key in sorted(labels))
    header.append("columns id type " + ("mol " if include_molecule_ids else "") + "xu yu zu")

    destination = Path(path)
    pending = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="ascii", newline="\n",
                                         dir=destination.parent, prefix=".pilots-frames-",
                                         delete=False) as stream:
            pending = Path(stream.name)
            stream.write("\n".join(header) + "\n")
            _write_trajectory(stream, frames, labels, include_molecule_ids,
                              scale=10.0 if length_unit == "nm" else 1.0)
        os.replace(pending, destination)
    finally:
        if pending is not None:
            pending.unlink(missing_ok=True)
