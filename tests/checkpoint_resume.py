"""Exercise checkpoint recovery via the CLI on a generated, irregularly sampled trajectory."""
import argparse
import json
import math
import os
from pathlib import Path
import struct
import subprocess
import tempfile


STEPS = (10, 12, 14, 17, 19, 21, 23, 28, 30, 32, 34, 36, 38, 41, 43, 45)
SPLIT = 7
OUTPUTS = ("exact.dat", "multi.dat")


def dump(start, stop):
    frames = []
    for i in range(start, stop):
        # The sole box change and largest sampling gap are at the restart boundary.
        frames.append(f"ITEM: TIMESTEP\n{STEPS[i]}\nITEM: NUMBER OF ATOMS\n2\n"
                      f"ITEM: BOX BOUNDS pp pp pp\n0 {100 + (i >= SPLIT)}\n0 100\n0 100\n"
                      f"ITEM: ATOMS id type xu yu zu\n1 1 {i * i} {i} 0\n2 1 {i} 1 2\n")
    return "".join(frames)


def config(checkpoint_out="state.bin", resume_from="state.bin", dt=0.5, alpha=False):
    text = f"[general]\ninput = input.dump\noutput_dir = out\ndt = {dt}\n"
    if checkpoint_out is not None:
        text += f"checkpoint_out = {checkpoint_out}\n"
    if resume_from is not None:
        text += f"resume_from = {resume_from}\n"
    text += "[groups]\nall = type:*\n"
    for name, backend in (("exact", "exact"), ("multi", "multitau")):
        text += (f"[measure.{name}]\ntype = msd\ncorrelator = {backend}\n"
                 f"remove_drift = false\nframe_end = {len(STEPS) - 1}\n"
                 f"mt_channels = 4\nmt_levels = 3\nblock_size = 3\noutput = {name}.dat\n")
    if alpha:
        text += ("[measure.untested]\ntype = alpha2\ncorrelator = exact\n"
                 f"frame_end = {len(STEPS) - 1}\noutput = alpha.dat\n")
    return text


def run(cli, directory, ini, reject=None):
    (directory / "run.ini").write_text(ini, encoding="utf-8")
    result = subprocess.run([cli, "--config", "run.ini"], cwd=directory, capture_output=True,
                            env={**os.environ, "OMP_NUM_THREADS": "1"}, text=True, timeout=40)
    if reject is not None:
        message = (result.stdout + result.stderr).lower()
        assert result.returncode != 0, f"expected rejection containing {reject!r}"
        assert reject in message, message
        return
    assert result.returncode == 0, result.stdout + result.stderr
    return json.loads((directory / "out/results.json").read_text(encoding="utf-8"))


def saved_files(directory):
    return {path.name: path.read_bytes() for path in directory.iterdir()}


def check_resume(cli, root):
    whole, split = root / "whole", root / "split"
    for directory in (whole, split):
        directory.mkdir()
    ini = config()
    (whole / "input.dump").write_text(dump(0, len(STEPS)), encoding="ascii")
    reference = run(cli, whole, ini)
    trajectory = split / "input.dump"
    trajectory.write_text(dump(0, SPLIT), encoding="ascii")
    prefix = run(cli, split, config(resume_from=None))
    assert prefix["run"]["frames_processed"] == SPLIT
    assert (split / "out/state.bin").stat().st_size > 0
    with trajectory.open("a", encoding="ascii") as stream:
        stream.write(dump(SPLIT, len(STEPS)))

    out = split / "out"
    before = saved_files(out)
    run(cli, split, config(checkpoint_out="next.bin", dt=0.25), reject="config")
    assert saved_files(out) == before
    resumed = run(cli, split, config(checkpoint_out="next.bin"))
    assert (out / "state.bin").read_bytes() == before["state.bin"] and (out / "next.bin").is_file()
    for filename in OUTPUTS:
        expected = (whole / "out" / filename).read_bytes()
        assert (split / "out" / filename).read_bytes() == expected, filename
        rows = [line.split() for line in expected.splitlines() if not line.startswith(b"#")]
        assert len(rows) >= 4 and len({float(row[2]) for row in rows}) >= 4, filename
        # One-step squared displacements are (2i+1)^2+1 and 1 for the two atoms.
        origins = len(STEPS) - 1
        msd_one = sum((2 * i + 1) ** 2 + 2 for i in range(origins)) / (2 * origins)
        assert float(rows[0][0]) == 1 and int(rows[0][3]) == origins, filename
        assert math.isclose(float(rows[0][2]), msd_one, rel_tol=1e-14), filename
    for result in (reference, resumed):
        assert result["run"]["frames_processed"] == len(STEPS)
        assert result["run"]["reader_offset"] == trajectory.stat().st_size
        assert all(result["profiling"]["measures"][name]["frames"] == len(STEPS)
                   for name in ("exact", "multi"))
    stats = reference["run"]["frame_stats"]
    assert stats["frames"] == len(STEPS) and stats["timestep_first"] == STEPS[0]
    assert stats["timestep_delta_max"] == 5 and stats["box_changes"] == len(STEPS) - SPLIT
    assert resumed["run"]["frame_stats"] == stats, resumed["run"]["frame_stats"]


def check_unsupported(cli, root):
    directory = root / "mixed"
    directory.mkdir()
    (directory / "input.dump").write_text(dump(0, len(STEPS)), encoding="ascii")
    result = run(cli, directory, config(checkpoint_out=None, resume_from=None, alpha=True))
    assert result["profiling"]["measures"]["untested"]["frames"] == len(STEPS)
    out = directory / "out"
    # Distinguish untouched outputs from files accidentally regenerated with identical data.
    (out / "results.json").write_text("preserve prior results", encoding="ascii")
    (out / "state.bin").write_bytes(b"preserve existing checkpoint")
    before = saved_files(out)
    for options in (config(resume_from=None, alpha=True), config(checkpoint_out=None, alpha=True)):
        run(cli, directory, options, reject="untested")
        assert saved_files(out) == before


def check_input_prefix(cli, root):
    directory = root / "changed"
    directory.mkdir()
    trajectory = directory / "input.dump"
    prefix = dump(0, SPLIT)
    trajectory.write_text(prefix, encoding="ascii")
    run(cli, directory, config())
    out = directory / "out"
    before = saved_files(out)
    # Edit one coordinate in frame 2, preserving the first frame, IDs, and byte length.
    row = "1 1 4 2 0\n"
    assert prefix.count(row) == 1
    modified = prefix.replace(row, "1 1 9 2 0\n") + dump(SPLIT, len(STEPS))
    for invalid in (modified, dump(0, SPLIT - 1)):
        trajectory.write_text(invalid, encoding="ascii")
        run(cli, directory, config(), reject="checkpoint")
        assert saved_files(out) == before


def prefix_digest(text):
    value = 1469598103934665603
    for byte in text.encode("ascii"):
        value = ((value ^ byte) * 1099511628211) & ((1 << 64) - 1)
    return struct.pack("=Q", value)


def check_legacy_identity(cli, root):
    directory = root / "v5-native"
    directory.mkdir()
    trajectory = directory / "input.dump"
    prefix = dump(0, SPLIT)
    suffix = dump(SPLIT, len(STEPS))
    trajectory.write_text(prefix, encoding="ascii")
    run(cli, directory, config())
    out = directory / "out"
    state = out / "state.bin"
    # v5 and v6 use the same binary layout. The v5 reader accumulated its
    # measures using first-frame types, even on subsequent reassignment.
    v6 = state.read_bytes()
    magic = b"PILOTSCHKPT"
    assert v6.startswith(magic + struct.pack("=I", 6))
    legacy = magic + struct.pack("=I", 5) + v6[len(magic) + 4:]
    original_digest = prefix_digest(prefix)
    assert legacy.count(original_digest) == 1

    original_row = "1 1 4 2 0\n"
    assert prefix.count(original_row) == 1
    changed_type = prefix.replace(original_row, "1 2 4 2 0\n")
    # This source/digest pair represents a v5-produced checkpoint whose
    # source bytes are authentic, but whose history violates atom identity.
    state.write_bytes(legacy.replace(original_digest, prefix_digest(changed_type)))
    trajectory.write_text(changed_type + suffix, encoding="ascii")
    before = saved_files(out)
    run(cli, directory, config(checkpoint_out="next.bin"), reject="type")
    assert saved_files(out) == before

    state.write_bytes(legacy)
    changed_coordinate = prefix.replace(original_row, "1 1 9 2 0\n")
    trajectory.write_text(changed_coordinate + suffix, encoding="ascii")
    before = saved_files(out)
    run(cli, directory, config(checkpoint_out="next.bin"), reject="prefix hash")
    assert saved_files(out) == before

    trajectory.write_text(prefix + suffix, encoding="ascii")
    migrated = run(cli, directory, config(checkpoint_out="next.bin"))
    assert migrated["run"]["frames_processed"] == len(STEPS)
    assert (out / "next.bin").read_bytes().startswith(magic + struct.pack("=I", 6))
    for name in OUTPUTS:
        assert (out / name).read_bytes() == (root / "whole" / "out" / name).read_bytes()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cli", type=Path)
    args = parser.parse_args()
    cli = args.cli.resolve()
    with tempfile.TemporaryDirectory(prefix="pilots-resume-") as tmp:
        root = Path(tmp)
        check_resume(cli, root)
        check_unsupported(cli, root)
        check_input_prefix(cli, root)
        check_legacy_identity(cli, root)


if __name__ == "__main__":
    main()
