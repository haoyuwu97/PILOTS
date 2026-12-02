"""Check offline whole-file fingerprints and checkpoint boundaries through the CLI."""
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


FIXTURE = Path(__file__).resolve().parents[1] / "examples" / "ionic_film"
CHECKPOINT = "checkpoint_out = state.bin\nresume_from = state.bin\n"


def digest(data):
    # PILOTS historically used this seed, which differs from the standard FNV seed.
    h = 1469598103934665603
    for byte in data:
        h = ((h ^ byte) * 1099511628211) & ((1 << 64) - 1)
    return f"{h:016x}"


def run(cli, case, data, options="", error=None):
    case.mkdir(exist_ok=True)
    (case / "trajectory").write_bytes(data)
    config = ("[general]\ninput = trajectory\ndt = 2e-13\noutput_dir = out\n"
              "expected_frame_count = 3\nflush_every_frames = 1\n"
              f"{options}[groups]\na = type:3\n[measure.a]\ntype = msd\n"
              "group = a\ncorrelator = exact\nremove_drift = false\noutput = msd.dat\n")
    (case / "run.ini").write_text(config, encoding="ascii")
    result = subprocess.run([cli, "--config", "run.ini"], cwd=case, capture_output=True,
                            text=True, env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=15)
    if error is None:
        assert result.returncode == 0, (case.name, result.stderr)
    else:
        assert result.returncode != 0 and error in result.stderr, (case.name, result.stderr)
    return json.loads((case / "out/results.json").read_text())["run"]


def check_complete(result, data):
    assert result["frames_processed"] == 3 and result["frame_count_status"] == "verified"
    fp = result["input_fingerprint"]
    assert fp["size_bytes"] == len(data)
    assert fp["hash_computed"] is True and fp["hash_kind"] == "fnv1a64", fp
    assert fp["hash_fnv1a64"] == digest(data), fp


def check_unhashed(result):
    fp = result["input_fingerprint"]
    assert fp["hash_computed"] is False and fp["hash_fnv1a64"] == "", fp
    assert fp["hash_kind"] == "none", fp


def exercise(cli, root):
    lf = (FIXTURE / "reference.dump").read_bytes().replace(b"\r\n", b"\n")
    assert lf.endswith(b"\n")
    crlf = lf.replace(b"\n", b"\r\n")
    # Empty lines after the last complete atom row belong to the whole-file
    # digest, but are outside the checkpoint prefix.
    tail = b"\n\r\n\r"
    for name, body, extra in (("lf", lf, b""), ("crlf", crlf, b""),
                              ("no-lf", lf[:-1], b""), ("trailing", crlf, tail)):
        result = run(cli, root / name, body + extra)
        check_complete(result, body + extra)
        assert result["reader_offset"] == len(body)
    reference = (root / "lf/out/msd.dat").read_bytes()

    # Reaching the declared frame count does not guarantee a clean EOF.
    pending = run(cli, root / "bad-tail", lf + b"unexpected\n", error="ITEM: TIMESTEP")
    assert pending["frames_processed"] == 3 and pending["frame_count_status"] == "pending"
    check_unhashed(pending)

    # A reader without native byte hashing must still provide the offline default.
    portable = (FIXTURE / "film.frames").read_bytes()
    check_complete(run(cli, root / "portable", portable, "input_format = pilots_frames_v1\n"),
                   portable)

    case = root / "resume"
    options = CHECKPOINT + "hash_input = true\n"
    prefix = crlf.rsplit(b"ITEM: TIMESTEP", 1)[0][:-2]
    pending = run(cli, case, prefix, options, error="expected_frame_count")
    assert pending["frames_processed"] == 2 and pending["frame_count_status"] == "pending"
    assert pending["reader_offset"] == len(prefix)
    assert (case / "out/state.bin").is_file()
    check_unhashed(pending)
    # Append the missing CRLF and frame. Reopen once more at the completed
    # checkpoint to verify that the trailing blank lines weren't saved twice.
    for _ in range(2):
        result = run(cli, case, crlf + tail, options)
        check_complete(result, crlf + tail)
        assert result["reader_offset"] == len(crlf)
        assert (case / "out/msd.dat").read_bytes() == reference

    # Opting out of the published digest must preserve checkpoint verification.
    case = root / "disabled"
    options = CHECKPOINT + "hash_input = false\n"
    disabled = run(cli, case, lf, options)
    check_unhashed(disabled)
    assert (case / "out/msd.dat").read_bytes() == reference
    modified = lf.replace(b"18.8", b"19.8", 1)
    assert modified != lf and len(modified) == len(lf)
    assert run(cli, case, modified, options, error="prefix hash") == disabled


if __name__ == "__main__":
    with TemporaryDirectory(prefix="pilots-fingerprint-") as tmp:
        exercise(Path(sys.argv[1]).resolve(), Path(tmp))
