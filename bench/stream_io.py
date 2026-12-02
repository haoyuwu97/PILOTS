"""Linux CLI I/O benchmark on repeated synthetic frames. No molecular dynamics is simulated."""
import argparse
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


# Fork from a small native process so the timed CLI does not inherit Python's RSS.
MONITOR = r"""
#define _GNU_SOURCE
#include <stdio.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <time.h>
#include <unistd.h>

static double seconds(struct timeval t) { return t.tv_sec + 1e-6*t.tv_usec; }

int main(int argc, char **argv) {
    struct timespec t0, t1;
    int go[2];
    if (argc < 2 || pipe(go)) return 1;
    pid_t pid = fork();
    if (pid < 0) { perror("fork"); return 1; }
    if (pid == 0) {
        char unused;
        close(go[1]);
        if (read(go[0], &unused, 1) != 0) _exit(1);
        close(go[0]);
        if (dup2(STDERR_FILENO, STDOUT_FILENO) < 0) _exit(1);
        execvp(argv[1], argv + 1);
        perror(argv[1]);
        _exit(127);
    }
    // Open while the child is alive. Closing the pipe releases it without
    // transferring any bytes. Read counters after exit and before reaping.
    close(go[0]);
    char path[64], line[256];
    snprintf(path, sizeof path, "/proc/%ld/io", (long)pid);
    FILE *f = fopen(path, "r");
    if (!f || clock_gettime(CLOCK_MONOTONIC, &t0)) {
        perror(path);
        if (write(go[1], "!", 1) < 0) perror("write");
        return 1;
    }
    close(go[1]);
    siginfo_t info;
    if (waitid(P_PID, pid, &info, WEXITED | WNOWAIT)) { perror("waitid"); return 1; }
    if (clock_gettime(CLOCK_MONOTONIC, &t1)) return 1;
    while (fgets(line, sizeof line, f)) fputs(line, stdout);
    if (ferror(f)) { perror(path); return 1; }
    fclose(f);

    struct rusage ru;
    int status;
    if (wait4(pid, &status, 0, &ru) < 0) { perror("wait4"); return 1; }
    if (!WIFEXITED(status)) return 128 + WTERMSIG(status);
    if (WEXITSTATUS(status)) return WEXITSTATUS(status);
    printf("peak_rss_kib: %ld\nwall_seconds: %.9f\nuser_seconds: %.6f\nsystem_seconds: %.6f\n",
           ru.ru_maxrss, (t1.tv_sec - t0.tv_sec) + 1e-9*(t1.tv_nsec - t0.tv_nsec),
           seconds(ru.ru_utime), seconds(ru.ru_stime));
    return 0;
}
"""


def measure(command, cwd=None):
    """Measure one CLI run. rchar includes startup I/O. read_bytes depends on cache state."""
    with TemporaryDirectory() as tmp:
        monitor = Path(tmp).resolve() / "monitor"
        subprocess.run(["cc", "-O2", "-x", "c", "-", "-o", monitor],
                       input=MONITOR, text=True, check=True)
        run = subprocess.run([monitor, *command], cwd=cwd, text=True, capture_output=True,
                             env={**os.environ, "OMP_NUM_THREADS": "1"})
    if run.returncode:
        raise RuntimeError(f"CLI or monitor failed ({run.returncode})\n{run.stderr}")
    fields = dict(line.split(":", 1) for line in run.stdout.splitlines())
    if not {"rchar", "read_bytes"} <= fields.keys():
        raise RuntimeError("Missing required Linux /proc/<pid>/io counters")
    result = {k: int(fields[k]) for k in ("rchar", "read_bytes", "peak_rss_kib")}
    result.update({k: float(fields[k]) for k in ("wall_seconds", "user_seconds", "system_seconds")})
    return result


ATOMS = 32 * 16 * 16


def generate(path, size_mib):
    rows = [f"ITEM: NUMBER OF ATOMS\n{ATOMS}\nITEM: BOX BOUNDS pp pp pp\n"
            "0 32\n0 16\n0 16\nITEM: ATOMS id type q xu yu zu\n"]
    for i in range(ATOMS):
        x, y, z = i % 32, i // 32 % 16, i // 512
        q = -1 if x < 16 else 1
        rows.append(f"{i + 1} 1 {q} {x + .5:.6f} {y + .5:.6f} {z + .5:.6f}\n")
    block = "".join(rows).encode("ascii")
    frames = 0
    with path.open("wb") as dump:
        while dump.tell() < size_mib * 2**20:
            dump.write(f"ITEM: TIMESTEP\n{frames}\n".encode("ascii"))
            dump.write(block)
            frames += 1
    return frames


def compare(root, size_mib, baseline, pilots):
    dump = root / "grid.dump"
    frames = generate(dump, size_mib)
    cfg = ("[general]\ninput = ../grid.dump\noutput_dir = out\ndt = 1\nhash_input = true\n"
           f"expected_frame_count = {frames}\n[groups]\ngrid = type:1\n")
    for mode, u, v in [("number", "x", "y"), ("charge", "z", "x")]:
        cfg += (f"[measure.{mode}]\ntype = 2d_map\ngroup = grid\nmode = {mode}\n"
                f"axis_u = {u}\naxis_v = {v}\nn_u_bins = 8\nn_v_bins = 8\noutput = {mode}.dat\n")
    case = dict(input_bytes=dump.stat().st_size, frames=frames, atoms=ATOMS)
    tables = {}
    for label, cli in [("baseline", baseline), ("candidate", pilots)]:
        work = root / label
        work.mkdir()
        (work / "run.ini").write_text(cfg, encoding="ascii")
        case[label] = measure([cli, "--config", "run.ini", "--threads", "1"], cwd=work)
        out = work / "out"
        run = json.loads((out / "results.json").read_text())["run"]
        fp = run["input_fingerprint"]
        digest = fp["hash_fnv1a64"]
        if (run["frame_count_status"] != "verified" or run["frames_processed"] != frames
                or fp["size_bytes"] != case["input_bytes"] or not fp["hash_computed"]
                or not digest or digest != case.get("hash_fnv1a64", digest)):
            raise RuntimeError(f"{label} frame count or input fingerprint failed verification")
        case["hash_fnv1a64"] = digest
        for mode in ("number", "charge"):
            table = (out / (mode + ".dat")).read_bytes()
            rows = [r.split() for r in table.splitlines() if r and not r.startswith(b"#")]
            if table != tables.get(mode, table) or len(rows) != 64:
                raise RuntimeError(f"{label} {mode} map failed verification")
            tables[mode] = table
            for cell, row in enumerate(rows):
                u, v = divmod(cell, 8)
                sign = -1 if mode == "charge" and v < 4 else 1
                expected = [u, v, (u + .5) / 8, (v + .5) / 8, 128 * sign, sign, frames]
                if list(map(float, row)) != expected:
                    raise RuntimeError(f"{label} {mode} map differs from grid at {u}, {v}")
    case["tables_identical"] = True
    return case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilots", type=Path, required=True, help="Candidate CLI")
    parser.add_argument("--baseline", type=Path, required=True, help="Reference CLI")
    parser.add_argument("--sizes-mib", type=int, nargs="+", default=[64, 1024],
                        help="Minimum sizes in MiB (default 64 1024)")
    parser.add_argument("--work-dir", type=Path, default=Path("."),
                        help="Directory on disk for temporary input and outputs (default .)")
    args = parser.parse_args()
    if min(args.sizes_mib) <= 0:
        parser.error("Sizes must be positive")
    cases = []
    for size in args.sizes_mib:
        with TemporaryDirectory(dir=args.work_dir) as tmp:
            cases.append(compare(Path(tmp), size, args.baseline.resolve(), args.pilots.resolve()))
    print(json.dumps(cases, indent=2))


if __name__ == "__main__":
    main()
