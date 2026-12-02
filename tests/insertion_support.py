"""Check pooled estimates and frame SEMs using one trial at each bin center."""
import json
from math import exp, inf, isclose, isnan, log, nan
import os
from pathlib import Path
import subprocess
import sys
import tempfile

# Without soft interactions, hard and total means must both equal the open fraction.
PROFILES = ("accessibility_profile", "widom_profile", "conditional_widom_profile")
FIELDS = [(0, "h", "h_rel", "minus_log_h_rel"),
          (1, "boltz", "boltz_rel", "mu_rel"),
          (2, "h", "h_rel", "mu_hard_rel"),
          (2, "full_boltz", "full_rel", "mu_full_rel")]


def check(row, **expected):
    for key, value in expected.items():
        actual = row[key]
        ok = isnan(actual) if isnan(value) else isclose(actual, value, abs_tol=1e-12)
        assert ok, (row["case"], key, actual, value)


def main(cli, root):
    def run(case, sites, start=0, soft=False):
        work = root / case
        work.mkdir()
        # The first bin (z=2) is the reservoir. Read the second bin (z=6).
        dump = "".join(f"ITEM: TIMESTEP\n{i}\nITEM: NUMBER OF ATOMS\n1\n"
                       "ITEM: BOX BOUNDS pp pp pp\n0 12\n0 12\n0 12\n"
                       f"ITEM: ATOMS id type xu yu zu\n1 1 6 6 {z}\n"
                       for i, z in enumerate(sites))
        cfg = "[general]\ninput = sites.dump\ndt = 1\noutput_dir = out\n"
        for profile in PROFILES:
            cfg += (f"[measure.{profile}]\ntype = {profile}\nframe_start = {start}\n"
                    "n_bins = 3\nsamples_plane = 1\nsamples_axis = 1\n"
                    "convergence_refine_factor = 1\nreservoir_hi_frac = 0.25\n"
                    "reservoir_use_right = false\n")
            cfg += ("probe_radius = 0\nenergy_model = lj126\nprobe_sigma = 1\n"
                    "occluder_sigma = 1\nsoft_cutoff = 2\n" if soft else "probe_radius = 1\n")
        (work / "sites.dump").write_text(dump, encoding="ascii")
        (work / "run.ini").write_text(cfg, encoding="ascii")
        proc = subprocess.run([cli, "--config", "run.ini"], cwd=work, text=True,
                              capture_output=True, timeout=30,
                              env={**os.environ, "OMP_NUM_THREADS": "1"})
        assert proc.returncode == 0, (case, proc.stderr)
        rows = []
        for profile in PROFILES:
            lines = (work / "out" / (profile + ".dat")).read_text().splitlines()
            names = next(s.split()[2:] for s in lines if s.startswith("# columns:"))
            values = next(s.split() for s in lines if s.startswith("1 "))
            assert len(values) == len(names)
            row = dict(zip(names, map(float, values)), case=(case, profile))
            check(row, n_frames=len(sites[start:]), n_trials_total=len(sites[start:]),
                  n_access_total=sum(soft or z != 6 for z in sites[start:]))
            rows.append(row)
        return rows

    # [0,1,1] has SEM 1/3. The two finite logs alone cannot give an all-frame SEM.
    changing = run("changing", [6, 10, 10])
    for i, raw, ratio, cost in FIELDS:
        check(changing[i], **{raw + "_mean": 2/3, raw + "_sem": 1/3,
                              ratio: 2/3, ratio + "_sem": 1/3,
                              cost: log(1.5), cost + "_sem": nan})
    check(changing[2], cond_boltz_mean=1, cond_boltz_sem=nan, cond_rel=1,
          cond_rel_sem=nan, mu_cond_rel=0, mu_cond_rel_sem=nan,
          identity_residual=0, identity_residual_sem=nan)
    for row in changing:
        check(row, conv_absdiff=nan, conv_absdiff_sem=nan, conv_reldiff=nan, conv_reldiff_sem=nan)

    blocked = run("blocked", [6, 6])
    bad_ref = run("blocked_reservoir", [2, 2])
    partial_ref = run("changing_reservoir", [2, 10, 10])
    for i, raw, ratio, cost in FIELDS:
        check(blocked[i], **{raw + "_mean": 0, raw + "_sem": 0, ratio: 0,
                             ratio + "_sem": 0, cost: inf, cost + "_sem": nan})
        check(bad_ref[i], **{raw + "_mean": 1, raw + "_res": 0, ratio: nan,
                             ratio + "_sem": nan, cost: nan, cost + "_sem": nan})
        check(partial_ref[i], **{raw + "_mean": 1, raw + "_sem": 0, ratio: 1.5,
                                 ratio + "_sem": nan, cost: -log(1.5), cost + "_sem": nan})
    check(blocked[2], cond_boltz_mean=nan, cond_rel=nan, mu_cond_rel=nan, identity_residual=nan)
    check(bad_ref[2], cond_boltz_res=nan, cond_rel=nan, mu_cond_rel=nan, identity_residual_sem=0)
    check(partial_ref[2], cond_boltz_sem=0, cond_rel=1, cond_rel_sem=nan, mu_cond_rel_sem=nan)

    for row in run("single", [10]):
        check(row, h_mean=1, **{k: nan for k in row if k.endswith("_sem")})
    for row in run("empty", [10], start=1):
        check(row, **{k: nan for k in row if k.endswith(("_mean", "_sem", "_res", "_rel"))})

    # At zero hard radius the coincident site is accessible but has zero LJ weight.
    cond = run("zero_weight", [6, 10, 10], soft=True)[2]
    check(cond, h_mean=1, cond_boltz_mean=2/3, cond_rel=2/3, cond_rel_sem=1/3,
          mu_cond_rel=log(1.5), mu_cond_rel_sem=nan)

    # Both weights are positive. The log of their pooled mean differs from
    # the mean of their logs. The SEM uses the latter frame observables.
    positive = run("positive", [7.125, 10], soft=True)
    energy = 4 * (1.125**-12 - 1.125**-6)
    cost = -log((exp(-energy) + 1) / 2)
    check(positive[1], mu_rel=cost, mu_rel_sem=abs(energy)/2)
    check(positive[2], mu_cond_rel=cost, mu_cond_rel_sem=abs(energy)/2,
          mu_full_rel=cost, mu_full_rel_sem=abs(energy)/2)

    out = root / "changing" / "out"
    for measure in json.loads((out / "results.json").read_text())["measures"]:
        lines = (out / (measure["type"] + ".dat")).read_text().splitlines()
        for key in ("sem_method", "sem_missing"):
            assert f"# {key}: {measure['params'][key]}" in lines


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="pilots-insertion-") as directory:
        main(Path(sys.argv[1]).resolve(), Path(directory))
