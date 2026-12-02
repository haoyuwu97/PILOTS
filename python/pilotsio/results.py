from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path, PurePosixPath, PureWindowsPath
from typing import Any, Dict, Iterator, List, Optional, Sequence, Union


def _resolve_output_path(output_dir: Path, p: str, recorded_dir: str) -> Path:
    # Native indexes can store a complete producer-side path (absolute or
    # relative to the CLI's working directory). Keep its layout on relocation.
    if recorded_dir:
        windows = "\\" in p or "\\" in recorded_dir or PureWindowsPath(recorded_dir).drive
        flavour = PureWindowsPath if windows else PurePosixPath
        try:
            relative = flavour(p).relative_to(flavour(recorded_dir))
        except ValueError:
            pass
        else:
            return output_dir.joinpath(*relative.parts).resolve(strict=False)
    pp = Path(p)
    return pp if pp.is_absolute() else (output_dir / pp).resolve(strict=False)


@dataclass
class PilotsResults:
    """Helper for reading PILOTS outputs.

    The stable contract for downstream tooling is `results.json`.
    This helper loads the index and provides convenience accessors.
    """

    output_dir: Path
    results_json_name: str = "results.json"

    _index: Optional[Dict[str, Any]] = None

    def index_path(self) -> Path:
        p = Path(self.results_json_name)
        return p if p.is_absolute() else (self.output_dir / p)

    def load_index(self, *, force: bool = False) -> Dict[str, Any]:
        if self._index is None or force:
            path = self.index_path()
            self._index = json.loads(path.read_text(encoding="utf-8"))
        return self._index

    def schema_version(self) -> str:
        idx = self.load_index()
        return str(idx.get("schema_version", ""))

    def measures(self) -> List[Dict[str, Any]]:
        idx = self.load_index()
        ms = idx.get("measures", [])
        if not isinstance(ms, list):
            return []
        return ms

    def list_measure_instances(self) -> List[str]:
        return [str(m.get("instance", "")) for m in self.measures()]

    def find_measure(self, name_or_type: str) -> Dict[str, Any]:
        matches: List[Dict[str, Any]] = []
        for m in self.measures():
            if m.get("instance") == name_or_type or m.get("type") == name_or_type:
                matches.append(m)

        if not matches:
            raise KeyError(f"Measure not found: {name_or_type}")
        if len(matches) > 1:
            names = [f"{mm.get('instance')} (type={mm.get('type')})" for mm in matches]
            raise KeyError(
                "Ambiguous measure selector. Provide an instance name. Candidates: " + ", ".join(names)
            )
        return matches[0]

    def dataset_path(self, measure: Union[str, Dict[str, Any]], output_index: int = 0) -> Path:
        m = self.find_measure(measure) if isinstance(measure, str) else measure
        outputs = m.get("outputs", [])
        if not outputs:
            raise KeyError(f"Measure '{m.get('instance')}' has no outputs")
        if output_index < 0 or output_index >= len(outputs):
            raise IndexError(f"output_index out of range: {output_index}")
        p = str(outputs[output_index].get("path", ""))
        if not p:
            raise KeyError(f"Measure '{m.get('instance')}' output has empty path")
        recorded_dir = self.load_index().get("run", {}).get("output_dir", "")
        return _resolve_output_path(self.output_dir, p, recorded_dir)

    def dataset_columns(self, measure: Union[str, Dict[str, Any]], output_index: int = 0) -> List[str]:
        m = self.find_measure(measure) if isinstance(measure, str) else measure
        outputs = m.get("outputs", [])
        cols = outputs[output_index].get("columns", []) if outputs else []
        return [str(c) for c in cols]

    def load_dataset_table(self, measure: Union[str, Dict[str, Any]], output_index: int = 0) -> List[List[float]]:
        """Load a dataset as a numeric table (list of rows).

        This uses a simple whitespace split and ignores comment lines starting with '#'.
        """

        path = self.dataset_path(measure, output_index=output_index)
        rows: List[List[float]] = []
        with path.open("r", encoding="utf-8") as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                rows.append([float(x) for x in s.split()])
        return rows

    def iter_coordination(self, measure: Union[str, Dict[str, Any]]) -> Iterator[Dict[str, Any]]:
        """Yield per-center counts with exact integer IDs and timesteps.

        Exhaust the iterator to check completeness. Memory use scales with
        the center selection, independently of the number of frames.
        """
        m = self.find_measure(measure) if isinstance(measure, str) else measure
        cols = ["frame", "timestep", "time", "atom_id", "cn"]
        p = m.get("params", {})
        if (self.schema_version() != "1.0" or m.get("type") != "coordination"
                or p.get("output_mode") != "per_center" or len(m.get("outputs", [])) != 1
                or self.dataset_columns(m) != cols):
            raise ValueError("Expected a per_center coordination table in results schema 1.0")
        run = self.load_index().get("run", {})
        stats = run.get("frame_stats", {})
        frames = stats.get("frames")
        if (run.get("frame_count_status") != "verified" or type(frames) is not int or frames < 1
                or any(type(run.get(k)) is not int or run[k] != frames
                       for k in ("expected_frame_count", "frames_processed"))):
            raise ValueError("Coordination requires verified general.expected_frame_count")
        try:
            start, end = int(str(p["frame_start"])), int(str(p["frame_end"]))
            centers, neighbors = m["n_selected"], int(str(p["n_selected_b"]))
            first, last = stats["timestep_first"], stats["timestep_last"]
            low, high = stats["timestep_delta_min"], stats["timestep_delta_max"]
            dt = float(str(run["dt"]))
        except (KeyError, TypeError) as exc:
            raise ValueError("Missing coordination or run metadata") from exc
        if end == -1:
            end = frames - 1
        if (not 0 <= start <= end < frames or type(centers) is not int
                or centers < 1 or neighbors < 1):
            raise ValueError("Invalid coordination frame range or selection size")
        stride = run.get("expected_timestep_stride")
        if (not math.isfinite(dt) or dt <= 0
                or any(type(i) is not int for i in (first, last, low, high))
                or not -(2**63) <= first <= last < 2**63
                or (stride is not None and (type(stride) is not int or stride < 1))
                or (frames > 1 and (not 0 < low <= high
                                    or (stride is not None and not low == stride == high)))):
            raise ValueError("Invalid run clock or timestep stride")

        max_cn = neighbors - (p.get("same_selection") == "1")
        ids, seen = set(), set()
        previous = None
        rows = 0
        with self.dataset_path(m).open(encoding="ascii") as stream:
            for number, line in enumerate(stream, 1):
                fields = line.split()
                if fields[:2] == ["#", "frame"] and fields[1:] != cols:
                    raise ValueError("Coordination header differs from index")
                if not fields or fields[0].startswith("#"):
                    continue
                if len(fields) != 5 or "_" in line:
                    raise ValueError(f"Malformed coordination row on line {number}")
                frame, step = int(fields[0]), int(fields[1])
                time, atom, cn = float(fields[2]), int(fields[3]), int(fields[4])
                if frame != start + rows // centers or frame > end:
                    raise ValueError(f"Unexpected coordination frame on line {number}")
                if rows % centers == 0:
                    seen.clear()
                    remaining = frames - 1 - frame
                    # Both endpoints constrain a subwindow, even for irregular steps.
                    if (not frame * low <= step - first <= frame * high
                            or not remaining * low <= last - step <= remaining * high
                            or (previous is not None and not low <= step - previous <= high)
                            or not math.isfinite(time) or not math.isclose(time, step * dt, rel_tol=1e-15)):
                        raise ValueError(f"Invalid coordination clock on line {number}")
                    previous, frame_time = step, time
                if step != previous or time != frame_time:
                    raise ValueError(f"Mixed coordination clocks on line {number}")
                if (not 0 < atom < 2**63 or atom in seen or (frame > start and atom not in ids)
                        or not 0 <= cn <= max_cn):
                    raise ValueError(f"Invalid coordination ID or count on line {number}")
                seen.add(atom)
                if frame == start:
                    ids.add(atom)
                rows += 1
                yield dict(frame=frame, timestep=step, time=time, atom_id=atom, cn=cn)
        if rows != (end - start + 1) * centers:
            raise ValueError("Incomplete coordination table")

    def probe_field(self, instances: Union[str, Sequence[str]], *, barrier_kbt: float,
                    first_step: int, last_step: int,
                    coarsen_uv: Union[tuple[int, int], List[int]] = (1, 1)) -> Dict[str, Any]:
        """Pool projected accessibility over a closed range of observed timesteps.

        Use one completed run with a verified expected frame count. Equal frame
        and seed weights apply even to irregular time series. Each unique seed
        retains its spatial count grid. The positive integer factors in
        coarsen_uv must divide the native u and v dimensions respectively.
        Aligned blocks pool counts before computing accessibility and cost.
        The output describes a test probe.
        Native table digests do not authenticate the underlying atom snapshots.
        """
        from .probe import _field

        try:
            return _field(self, instances, barrier_kbt, first_step, last_step, coarsen_uv)
        except (KeyError, TypeError, OverflowError) as exc:
            raise ValueError(f"Invalid probe parameters or results metadata: {exc}") from exc

    def load_msd_records(self, measure: Union[str, Dict[str, Any]]) -> List[Dict[str, Any]]:
        """Read named MSD rows, returning None for unavailable block SEMs.

        Counts are integers. A block estimate describes within-run variation.
        Block independence and uncertainty across trajectories require separate
        evidence. Time and length conventions come from the run metadata.
        """
        m = self.find_measure(measure) if isinstance(measure, str) else measure
        if m.get("type") != "msd" or self.schema_version() != "1.0":
            raise ValueError("Expected an MSD measure in results schema 1.0")
        cols = self.dataset_columns(m)
        required = {"lag", "time", "msd", "count_pairs", "sem", "n_blocks", "mean_dtimestep"}
        if not required.issubset(cols) or len(set(cols)) != len(cols) or "sem_status" in cols:
            raise ValueError("Missing or ambiguous MSD columns")

        params = m.get("params", {})
        if "block_size" not in params:
            raise ValueError("Missing MSD block_size")
        block_size = int(str(params["block_size"]))
        if block_size < 0:
            raise ValueError("MSD block_size must be nonnegative")
        # Older schema 1.0 files used the same estimator without these fields.
        if (params.get("sem_method", "block_means") != "block_means"
                or str(params.get("sem_min_blocks", "2")) != "2"
                or str(params.get("sem_unavailable_value", "0")) != "0"):
            raise ValueError("Unsupported MSD SEM convention")

        records = []
        with self.dataset_path(m).open(encoding="utf-8") as f:
            for line_number, line in enumerate(f, 1):
                fields = line.split()
                if fields[:2] == ["#", "columns:"] and fields[2:] != cols:
                    raise ValueError("MSD columns differ between the table and index")
                if fields[:2] == ["#", "block_size:"] and fields[2:3] != [str(block_size)]:
                    raise ValueError("MSD block_size differs between the table and index")
                if not fields or fields[0].startswith("#"):
                    continue
                if len(fields) != len(cols):
                    raise ValueError(f"Wrong MSD row width on line {line_number}")
                row: Dict[str, Any] = {
                    name: int(value) if name in ("count_pairs", "n_blocks") else float(value)
                    for name, value in zip(cols, fields)
                }
                pairs, blocks = row["count_pairs"], row["n_blocks"]
                if pairs <= 0 or blocks < 0 or blocks * block_size > pairs or (not block_size and blocks):
                    raise ValueError(f"Invalid MSD count_pairs or n_blocks on line {line_number}")
                if any(not math.isfinite(value) for value in row.values()) or row["sem"] < 0:
                    raise ValueError(f"Invalid MSD value on line {line_number}")
                if blocks < 2:
                    if row["sem"] != 0:
                        raise ValueError(f"SEM without sufficient blocks on line {line_number}")
                    row["sem"] = None
                    row["sem_status"] = "insufficient_blocks" if block_size else "disabled"
                else:
                    row["sem_status"] = "block_estimate"
                records.append(row)
        return records

    def load_dataset_dataframe(self, measure: Union[str, Dict[str, Any]], output_index: int = 0):
        """Load a dataset into a pandas DataFrame.

        Requires `pandas`.
        """

        try:
            import pandas as pd  # type: ignore
        except Exception as e:
            raise ImportError(
                "pandas is required for load_dataset_dataframe(). Install with: pip install 'pilotsio[pandas]'"
            ) from e

        path = self.dataset_path(measure, output_index=output_index)
        cols = self.dataset_columns(measure, output_index=output_index)

        df = pd.read_csv(
            path,
            sep=r"\s+",
            comment="#",
            header=None,
            names=cols if cols else None,
        )
        return df
