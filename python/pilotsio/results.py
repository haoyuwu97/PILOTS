from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path, PurePosixPath, PureWindowsPath
from typing import Any, Dict, List, Optional, Sequence, Union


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
