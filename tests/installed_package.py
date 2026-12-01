"""Run the external C++ and CLI consumers of a relocated PILOTS installation."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


TESTS = Path(__file__).resolve().parent


def run(command, **kwargs):
    return subprocess.run(command, check=True, text=True,
                          env={**os.environ, "OMP_NUM_THREADS": "1"}, **kwargs)


def compare_analysis(cli, client, root):
    version = run([cli, "--version"], stdout=subprocess.PIPE).stdout.strip()
    cli_types = run([cli, "--list-measures"], stdout=subprocess.PIPE).stdout.splitlines()
    client_types = run([client, "--list-measures"], stdout=subprocess.PIPE).stdout.splitlines()
    if cli_types != client_types:
        raise ValueError("Installed CLI and linked client expose different measure registries")
    # Sentinels from separate compilation units catch registration-only objects
    # dropped from static builds, including when CLI and library lose the same ones.
    required = {"msd", "alpha2", "rdf", "profile1d", "rg_ree", "current_acf", "species_msd"}
    if missing := required.difference(client_types):
        raise ValueError(f"Missing registered measures: {sorted(missing)}")

    tables = []
    for name, command in (("standalone", [cli, "--config"]), ("linked", [client])):
        case = root / name
        (case / "data").mkdir(parents=True)
        (case / "configs").mkdir()
        shutil.copy2(TESTS / "data/sample.dump", case / "data")
        config = case / "configs/msd.ini"
        shutil.copy2(TESTS / "configs/msd.ini", config)
        run([*command, config], cwd=case)
        output = case / "configs/_out"
        index = json.loads((output / "results.json").read_text())
        if index["pilots_version"] != version:
            raise ValueError(f"{name}: results version differs from installed CLI version {version}")
        if index["run"]["frames_processed"] != 3 or index["measures"][0]["type"] != "msd":
            raise ValueError(f"{name}: expected MSD over all three fixture frames")
        table = (output / "msd_all.dat").read_text()
        rows = [line.split() for line in table.splitlines() if line and not line.startswith("#")]
        # The manufactured four-atom trajectory has exact drift-corrected MSDs.
        values = [(int(row[0]), float(row[2]), int(row[3])) for row in rows]
        if values != [(1, 0.4375, 2), (2, 1.375, 1)]:
            raise ValueError(f"{name}: incorrect (lag, MSD, pair count): {values}")
        tables.append(table)
    if tables[0] != tables[1]:
        raise ValueError("C++ and CLI produced different MSD tables")
    print(f"Installed CLI and C++ consumer agree on {len(cli_types)} measure names "
          "and drift-corrected MSD at both fixture lags.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path, help="Built PILOTS directory ready for cmake --install")
    parser.add_argument("--cmake", default="cmake")
    parser.add_argument("--config", default="Release", help="CMake configuration to install")
    parser.add_argument("--expect-openmp", choices=("0", "1"), help="Check the exported OpenMP setting")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="pilots-install-") as work:
        root = Path(work)
        original = root / "original prefix"
        prefix = root / "moved prefix"
        run([args.cmake, "--install", args.build.resolve(), "--prefix", original, "--config", args.config])
        original.rename(prefix)

        source = root / "external consumer"
        shutil.copytree(TESTS / "installed_consumer", source)
        build = root / "external build"
        run([args.cmake, "-S", source, "-B", build, f"-DCMAKE_PREFIX_PATH={prefix}",
             f"-DCMAKE_BUILD_TYPE={args.config}"])
        run([args.cmake, "--build", build, "--config", args.config])
        selected = (build / f"paths-{args.config}.txt").read_text().splitlines()
        config, cli, core, client = map(Path, selected[:4])
        for path in (config, cli, core, *map(Path, selected[4].split(";"))):
            if not path.exists() or prefix not in path.resolve().parents:
                raise ValueError(f"Package resolved outside relocated prefix or missing: {path}")
        if args.expect_openmp is not None:
            actual = run([client, "--openmp"], stdout=subprocess.PIPE).stdout.strip()
            if actual != args.expect_openmp:
                raise ValueError(f"Imported target advertises PILOTS_HAS_OPENMP={actual}, "
                                 f"expected {args.expect_openmp}")
        reader = (build / f"external-reader-{args.config}.txt").read_text().strip()
        run([reader, root])
        compare_analysis(cli, client, root)


if __name__ == "__main__":
    main()
