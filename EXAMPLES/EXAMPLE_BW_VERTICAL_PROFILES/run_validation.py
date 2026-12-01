#!/usr/bin/env python3
"""Generate a table and compare complete closed-domain IMEX transport runs."""
import argparse
import csv
import math
import shutil
import subprocess
from pathlib import Path

from create_example import EXAMPLE, prepare

CELLS = 400
FIELD_WIDTH = 20
CONSERVATION_TOLERANCE = 1.0e-8


def run_command(command, directory, log_name, expect_failure=False):
    with (directory / log_name).open("w", encoding="utf-8") as log:
        process = subprocess.run(command, cwd=directory, stdout=log,
                                 stderr=subprocess.STDOUT, timeout=300, check=False)
    text = (directory / log_name).read_text(encoding="utf-8", errors="replace")
    if expect_failure:
        if process.returncode == 0:
            raise AssertionError("Unsupported profile/source combination was accepted")
        return text
    if process.returncode != 0:
        raise RuntimeError(f"{command[0]} failed in {directory}:\n{text[-12000:]}")
    return text


def snapshot(root, name, index):
    output = root / "OUTPUT" / name
    paths = list((output / "snapshots").glob(f"{index:04d}_t_*/{name}_{index:04d}.q_2d"))
    if len(paths) != 1:
        raise AssertionError(f"Expected one snapshot at index {index}: {paths}")
    data = []
    for line in paths[0].read_text(encoding="ascii").splitlines():
        if not line.strip():
            continue
        if len(line) != 7 * FIELD_WIDTH:
            raise AssertionError(f"Invalid conservative snapshot record in {paths[0]}")
        row = tuple(float(line[i:i + FIELD_WIDTH].replace("D", "E"))
                    for i in range(0, len(line), FIELD_WIDTH))
        if not all(map(math.isfinite, row)):
            raise AssertionError(f"Nonfinite conservative state in {paths[0]}")
        mass, energy, solid = row[2], row[5], row[6]
        if not (mass > 0.0 and energy > 0.0 and 0.0 <= solid <= mass):
            raise AssertionError(f"Inadmissible wet state in {paths[0]}")
        data.append(row)
    if len(data) != CELLS:
        raise AssertionError(f"Expected {CELLS} cells in {paths[0]}")
    return data


def inventory(data):
    # Constant cell area cancels in relative comparisons.
    return tuple(math.fsum(row[i] for row in data) for i in (2, 5, 6))


def relative_error(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1.0)


def check_run(directory, name):
    output = directory / "OUTPUT" / name
    with (output / "metadata/output_manifest.csv").open(newline="", encoding="utf-8") as stream:
        manifest = list(csv.DictReader(stream))
    if [int(row["snapshot_index"]) for row in manifest] != [0, 1, 2]:
        raise AssertionError(f"Unexpected output indices in {name}")
    times = [float(row["time_seconds"]) for row in manifest]
    if not all(math.isfinite(t) for t in times) or any(
        abs(actual - expected) > 1.0e-8 for actual, expected in zip(times, (0, 10, 20))
    ):
        raise AssertionError(f"Unexpected output times in {name}: {times}")
    if not (output / "fields" / f"{name}.nc").is_file():
        raise AssertionError(f"Missing NetCDF output in {name}")
    initial = snapshot(directory, name, 0)
    baseline = inventory(initial)
    for index in (1, 2):
        data = snapshot(directory, name, index)
        errors = [relative_error(a, b) for a, b in zip(baseline, inventory(data))]
        print(f"{name}, t={times[index]:g}: mass, energy, solid relative errors = {errors}")
        if max(errors) > CONSERVATION_TOLERANCE:
            raise AssertionError(f"Closed-domain conservation failure in {name}: {errors}")
    return initial, data


def validate(solver, generator, workdir):
    workdir.mkdir(parents=True, exist_ok=False)
    table_input = EXAMPLE.parent / "EXAMPLE_VERTICAL_PROFILES/cerminara.nml"
    table = workdir / "cerminara.nc"
    run_command([str(generator), str(table_input), str(table)], workdir, "generator.log")
    results = {}
    for family in ("uniform", "cerminara"):
        case = workdir / family
        prepare(case, family, CELLS)
        if family == "cerminara":
            shutil.copyfile(table, case / "cerminara.nc")
        run_command([str(solver)], case, "solver.log")
        results[family] = check_run(case, f"bw_{family}")
    for left, right in zip(results["uniform"][0], results["cerminara"][0]):
        if any(relative_error(a, b) > CONSERVATION_TOLERANCE for a, b in zip(left, right)):
            raise AssertionError("The zero-velocity initial conservative states differ")
    if results["uniform"][1] == results["cerminara"][1]:
        raise AssertionError("Uniform and nonuniform solutions are identical after transport")
    rejected = workdir / "unsupported_source"
    prepare(rejected, "cerminara", CELLS)
    shutil.copyfile(table, rejected / "cerminara.nc")
    path = rejected / "IMEX_SfloW2D.inp"
    text = path.read_text(encoding="ascii").replace("RHEOLOGY_FLAG=F", "RHEOLOGY_FLAG=T")
    path.write_text(text, encoding="ascii")
    log = run_command([str(solver)], rejected, "solver.log", expect_failure=True)
    if "requires all physical sources to be disabled" not in log:
        raise AssertionError(f"Unexpected rejection diagnostic:\n{log[-12000:]}")
    print("PASS: profile-aware transport, closed-domain conservation and source restriction")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--generator", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    args = parser.parse_args()
    validate(args.solver.resolve(), args.generator.resolve(), args.workdir.resolve())


if __name__ == "__main__":
    main()
