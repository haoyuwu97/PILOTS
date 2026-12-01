"""Cross-reader CLI verification with a six-site film, named species and length conversion."""
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


FIXTURE = Path(__file__).resolve().parents[1] / "examples/ionic_film"


def run(cli, case, config, filename, contents, error=()):
    case.mkdir()
    (case / filename).write_text(contents, encoding="utf-8")
    (case / "run.ini").write_text(config, encoding="utf-8")
    result = subprocess.run(
        [cli, "--config", "run.ini"], cwd=case, capture_output=True, text=True,
        env={**os.environ, "OMP_NUM_THREADS": "1"}, timeout=15)
    if error:
        assert result.returncode != 0, f"{case.name} unexpectedly succeeded"
        assert any(term.lower() in result.stderr.lower() for term in error), result.stderr
        return result.stderr
    assert result.returncode == 0, result.stderr
    return json.loads((case / "results/results.json").read_text())


def known_tables(case):
    def read(name):
        lines = (case / "results" / name).read_text().splitlines()
        return [list(map(float, l.split())) for l in lines if l and not l.startswith("#")]

    rdf, msd = read("contact.dat"), read("msd.dat")
    assert len(rdf) == 2 and len(msd) == 3
    for row, value in zip(rdf, [0.5, 5/6]):
        assert math.isclose(row[4], value, rel_tol=1e-12) and row[5] == 3
    for row, step, value in zip(msd, [5, 10, 15], [1, 4, 5]):
        assert row[0] == row[6] == row[7] == row[8] == step
        assert math.isclose(row[1], step * 2e-13, rel_tol=1e-12)
        assert math.isclose(row[2], value, rel_tol=1e-12) and row[3] == 1
    return rdf + msd


def remap_cations_without_molecules(data):
    lines = []
    for line in data.splitlines():
        fields = line.split()
        if fields[0] == "columns":
            fields.remove("mol")
        elif fields[:2] == ["TYPE", "3"]:
            fields[1] = "31"
        elif fields[0].isdigit():
            del fields[2]
            if fields[1] == "3":
                fields[1] = "31"
        lines.append(" ".join(fields))
    return "\n".join(lines)


def native_fixed_identity(cli, root):
    config = """[general]
input = sites.dump
dt = 1
output_dir = results
[groups]
a = type:1
b = type:2
[measure.contacts]
type = rdf
group = a
group_b = b
r_max = 2
dr = 2
output = contact.dat
"""
    # Atom 202 is one length unit from A, and 303 is seven away. Exchanging
    # their types would change the pair count from 1 to 0 (two-frame mean 0.5).
    first = ["101 1 7 1 1 1", "202 2 8 2 1 1", "303 3 9 8 1 1"]
    def frame(step, columns, rows):
        return (f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n3\n"
                f"ITEM: BOX BOUNDS pp pp pp\n0 20\n0 20\n0 20\nITEM: ATOMS {columns}\n"
                + "\n".join(rows) + "\n")

    columns = "id type mol xu yu zu"
    start = frame(10, columns, first)
    permuted = list(reversed(first))
    stable = root / "native_fixed_ids"
    run(cli, stable, config, "sites.dump", start + frame(20, columns, permuted))
    rows = (stable / "results/contact.dat").read_text().splitlines()
    numeric = [line.split() for line in rows if line and not line.startswith("#")]
    assert len(numeric) == 1
    assert float(numeric[0][4]) == 1.0 and int(numeric[0][5]) == 2

    changed_types = ["303 2 9 8 1 1", "202 3 8 2 1 1", first[0]]
    error = run(cli, root / "native_type_exchange", config, "sites.dump",
                start + frame(20, columns, changed_types), error=("type",))
    assert "303" in error and "timestep 20" in error, error

    # Reordered header and rows are legal when enabled. Changing the molecule
    # assignment of atom 202 without changing its type is still unsupported.
    reordered = "mol xu yu zu type id"
    second = ["9 8 1 1 3 303", "8 2 1 1 2 202", "7 1 1 1 1 101"]
    allow = config.replace("[general]", "[general]\nallow_header_change = true")
    run(cli, root / "native_columns_reordered", allow, "sites.dump",
        start + frame(20, reordered, second))
    second[1] = "7 2 1 1 2 202"
    error = run(cli, root / "native_molecule_change", allow, "sites.dump",
                start + frame(20, reordered, second), error=("mol",))
    assert "202" in error and "timestep 20" in error, error


def main(cli):
    data = (FIXTURE / "film.frames").read_text()
    config = (FIXTURE / "film.ini").read_text()
    native = (FIXTURE / "reference.dump").read_text()
    numeric = config.replace("species:cation", "type:3").replace("species:anion", "type:7")
    native_config = numeric.replace("input_format = pilots_frames_v1", "dt = 2e-13").replace(
        "input = film.frames", "input = reference.dump")

    with tempfile.TemporaryDirectory(prefix="pilots-interchange-") as directory:
        root = Path(directory)
        native_fixed_identity(cli, root)
        native_idx = run(cli, root / "native", native_config, "reference.dump", native)
        idx = run(cli, root / "neutral", config, "film.frames", data)
        native_run = native_idx["run"]
        neutral = idx["run"]
        assert neutral["frame_stats"] == native_run["frame_stats"]
        assert neutral["input_format"] == "pilots_frames_v1" and neutral["dt_unit"] == "s"
        info = neutral["reader_metadata"]
        assert info["source_length_unit"] == "nm" and info["analysis_length_unit"] == "angstrom"
        assert info["coordinates"] == "unwrapped_cartesian" and info["step_seconds"] == 2e-13
        assert [info[k] for k in ["parent_id", "model_id", "protocol_id"]] == [
            "prescribed-slab", "ionic-film-fixture-v1", "translated-cations"]
        assert info["species"] == {"11": "matrix", "3": "cation", "7": "anion", "20": "solvent"}
        assert neutral["dt"] == native_run["dt"] == 2e-13
        reference = known_tables(root / "native")
        for a, b in zip(known_tables(root / "neutral"), reference):
            assert len(a) == len(b)
            assert all(math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-24) for x, y in zip(a, b))

        # A portable file may omit all molecule IDs, use a different type code
        # for the same species, and end immediately after a complete final row.
        remapped = remap_cations_without_molecules(data)
        # The union contains both mobile species; the atom-ID filter selects the cations.
        composite = config.replace("species:cation", "species:cation,anion;id:71,72")
        run(cli, root / "remapped", composite, "film.frames", remapped)
        known_tables(root / "remapped")

        invalid_inputs = [
            ("unknown_unit", "length_unit nm", "length_unit bohr", ("unit",)),
            ("invalid_pbc", "pbc xyz", "pbc xy", ("pbc", "periodic")),
            ("wrapped", "coordinates unwrapped_cartesian", "coordinates wrapped_cartesian", ("coordinates", "unwrapped")),
            ("duplicate_label", "TYPE 7 anion", "TYPE 7 cation", ("species", "label")),
            ("undeclared_type", "71 3 0 1.78", "71 9 0 1.78", ("type", "species")),
            ("changed_type", "71 3 0 1.88", "71 7 0 1.88", ("type", "identity")),
            ("changed_molecule", "40 11 4 0.50 0.50 0.20\n50", "40 11 8 0.50 0.50 0.20\n50", ("mol", "identity")),
            ("duplicate_id", "71 3 0 1.88", "72 3 0 1.88", ("duplicate", "repeat")),
            ("bad_box", "BOX -0.2 1.8", "BOX 1.8 -0.2", ("box", "cell", "bound")),
            ("repeated_step", "FRAME 105 6", "FRAME 100 6", ("increasing", "step")),
        ]
        for name, old, new, errors in invalid_inputs:
            assert old in data, old
            run(cli, root / name, config, "film.frames", data.replace(old, new, 1), error=errors)
        truncated = data.rsplit("\n", 2)[0] + "\n"
        run(cli, root / "truncated", config, "film.frames", truncated, error=("truncat", "end", "eof"))
        for key, value in [("follow", "true"), ("checkpoint_out", "checkpoint.bin")]:
            altered = config.replace("[general]", f"[general]\n{key} = {value}")
            run(cli, root / key, altered, "film.frames", data, error=(key, "checkpoint" if key == "checkpoint_out" else "follow"))
        run(cli, root / "unknown_label", config.replace("species:cation", "species:made_up"),
            "film.frames", data, error=("species", "made_up"))
        run(cli, root / "no_dictionary", native_config.replace("type:3", "species:cation"),
            "reference.dump", native, error=("species", "dictionary"))
        run(cli, root / "mismatched_dt", config.replace("[general]", "[general]\ndt = 2e-15"),
            "film.frames", data, error=("dt", "step_seconds"))
        run(cli, root / "missing_step", config.replace("[general]", "[general]\nexpected_timestep_stride = 5"),
            "film.frames", data, error=("stride", "cadence"))
        run(cli, root / "unknown_format", config.replace("pilots_frames_v1", "no_such_reader"),
            "film.frames", data, error=("format", "reader"))


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
