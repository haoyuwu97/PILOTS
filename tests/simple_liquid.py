"""Compare the public liquid example with the exact, hand-counted coordination."""
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

cli = Path(sys.argv[1]).resolve()
source = Path(__file__).resolve().parents[1] / "examples" / "simple_liquid"
with tempfile.TemporaryDirectory() as tmp:
    work = Path(tmp)
    for name in ("tilted.dump", "coordination.ini"):
        shutil.copyfile(source / name, work / name)
    subprocess.run([str(cli), "--config", str(work / "coordination.ini")], check=True)
    lines = (work / "results" / "rdf.dat").read_text().splitlines()
    bins = [list(map(float, line.split())) for line in lines if line and not line.startswith("#")]
    if len(bins) != 4 or any(row[5] != 2 for row in bins):
        raise ValueError("Expected four shells and two contributing frames")
    if any(row[4] != 0 for row in bins[:-1]):
        raise ValueError("A contact was counted below 2.4 angstrom")
    if not math.isclose(bins[-1][4], 1 / 3, abs_tol=1e-12):
        raise ValueError(f"Expected coordination 1/3 at 3.2 angstrom, got {bins[-1][4]}")
