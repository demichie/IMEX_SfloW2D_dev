#!/usr/bin/env python3
"""Generate a table and compare closed and dry-inlet IMEX transport runs."""
import argparse
import csv
import math
import re
import sys
import shutil
import subprocess
from pathlib import Path

from create_example import EXAMPLE, LENGTH, prepare

import numpy as np

sys.path.insert(0, str(EXAMPLE.parents[1] / "TESTS/TEST_VERTICAL_PROFILES"))
from validate_offgrid import Table, from_table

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
        if mass == 0.0:
            if any(row[2:]):
                raise AssertionError(f"Nonzero dry inventory in {paths[0]}")
        elif not (mass > 0.0 and energy > 0.0 and 0.0 <= solid <= mass):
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


def parameter(directory, key):
    text = (directory / "IMEX_SfloW2D.inp").read_text(encoding="ascii")
    matches = re.findall(r"^\s*" + re.escape(key) + r"\s*=\s*([^,\n]+)", text, re.M)
    if len(matches) != 1:
        raise AssertionError(f"Expected one input parameter {key}")
    return float(matches[0].replace("D", "E"))


def inlet_reference(directory, family, table):
    """Independent flux from prescribed Favre discharge and table moments."""
    read = lambda key: parameter(directory, key)
    h, discharge = read("H_BCW%VALUE"), read("HU_BCW%VALUE")
    xs, t = read("XS_BCW%VALUE"), read("T_BCW%VALUE")
    pressure, gas_constant = read("PRES"), read("SP_GAS_CONST_A")
    rho = np.array([read("RHO_S"), pressure / (gas_constant * t)])
    cp = np.array([read("SP_HEAT_S"), read("SP_HEAT_A")])
    x = np.array([xs, 1.0 - xs])
    density = 1.0 / np.sum(x / rho)
    mass_flux = density * discharge
    u = discharge / h
    if family == "uniform":
        cm = cmomentum = 1.0
        rates = (mass_flux, mass_flux * t * (cp @ x), mass_flux * xs)
    else:
        if h < table.attrs["h_min"] * table.attrs["transition_ratio"]:
            raise AssertionError("Inlet reference must be above the thin-layer blend")
        coords = {"total_solid_mass_fraction": xs, "density_contrast": 1.0 - rho[1] / rho[0]}
        q, flux, _, _ = from_table(table, h, 1.0, t, x, rho, cp, coords)
        cm = flux[0] / q[0]
        cmomentum = flux[1] / q[1]
        u = mass_flux / flux[0]
        rates = (mass_flux, u * flux[2], u * flux[3])
    ambient_density = pressure / (gas_constant * read("T_AMBIENT"))
    reduced_g = read("GRAV") * (density - ambient_density) / density
    lambda_minus = cmomentum * u - math.sqrt(
        cmomentum * (cmomentum - cm) * u**2 + reduced_g * h)
    if not lambda_minus > 0:
        raise AssertionError(f"Prescribed inlet is not supercritical: {lambda_minus}")
    print(f"{family}: geometric U={u:.8g}, reduced lambda-={lambda_minus:.8g}, "
          f"inlet fluxes (mass, energy, solids)={rates}")
    return rates


def front_position(data, directory):
    """Use a fixed physical threshold (1 cm depth) for both closures."""
    read = lambda key: parameter(directory, key)
    rho_s, cp_s, cp_a = read("RHO_S"), read("SP_HEAT_S"), read("SP_HEAT_A")
    pressure, gas_constant = read("PRES"), read("SP_GAS_CONST_A")
    positions = []
    for row in data:
        mass, energy, solid = row[2], row[5], row[6]
        if mass == 0:
            continue
        air = mass - solid
        temperature = energy / (cp_s * solid + cp_a * air)
        h = solid / rho_s + air * gas_constant * temperature / pressure
        if h >= 0.01:
            positions.append(row[0])
    return max(positions, default=0.0)


def check_run(directory, name, case, rates=None):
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
    if case == "inlet" and any(any(row[2:]) for row in initial):
        raise AssertionError("Inlet domain was not initially dry")
    if case == "closed" and any(row[2] <= 0.0 for row in initial):
        raise AssertionError("Closed regression was not initially wet")
    dx = LENGTH / CELLS
    front = 0.0
    for index in (1, 2):
        data = snapshot(directory, name, index)
        if case == "inlet":
            if any(data[-1][2:]):
                raise AssertionError("Inlet regression reached the outlet before the budget check")
            expected = tuple(rate * times[index] for rate in rates)
            observed = tuple(value * dx for value in inventory(data))
            position = front_position(data, directory)
            if position <= front:
                raise AssertionError(f"Front failed to advance in {name}")
            front = position
            print(f"{name}, t={times[index]:g}: front (h >= 0.01 m) = {front:g} m")
        else:
            if any(row[2] <= 0.0 for row in data):
                raise AssertionError("Closed regression lost wet cells")
            expected, observed = baseline, inventory(data)
        errors = [relative_error(a, b) for a, b in zip(expected, observed)]
        print(f"{name}, t={times[index]:g}: mass, energy, solid relative errors = {errors}")
        if max(errors) > CONSERVATION_TOLERANCE:
            raise AssertionError(f"Conservation failure in {name}: {errors}")
    return initial, data


def validate(solver, generator, workdir):
    workdir.mkdir(parents=True, exist_ok=False)
    table_input = EXAMPLE.parent / "EXAMPLE_VERTICAL_PROFILES/cerminara.nml"
    table = workdir / "cerminara.nc"
    run_command([str(generator), str(table_input), str(table)], workdir, "generator.log")
    reference_table = Table(table)
    for scenario in ("closed", "inlet"):
        results = {}
        for family in ("uniform", "cerminara"):
            case = workdir / f"{scenario}_{family}"
            prepare(case, family, CELLS, scenario)
            if family == "cerminara":
                shutil.copyfile(table, case / "cerminara.nc")
            rates = inlet_reference(case, family, reference_table) if scenario == "inlet" else None
            run_command([str(solver)], case, "solver.log")
            results[family] = check_run(case, f"bw_{scenario}_{family}", scenario, rates)
        for left, right in zip(results["uniform"][0], results["cerminara"][0]):
            if any(relative_error(a, b) > CONSERVATION_TOLERANCE for a, b in zip(left, right)):
                raise AssertionError("Initial conservative states differ")
        if results["uniform"][1] == results["cerminara"][1]:
            raise AssertionError("Uniform and nonuniform solutions are identical after transport")
        if scenario == "inlet":
            mass_u = inventory(results["uniform"][1])[0]
            mass_c = inventory(results["cerminara"][1])[0]
            if relative_error(mass_u, mass_c) > CONSERVATION_TOLERANCE:
                raise AssertionError("Favre inlet mass inventories differ")
    rejected = workdir / "unsupported_source"
    prepare(rejected, "cerminara", CELLS, "closed")
    shutil.copyfile(table, rejected / "cerminara.nc")
    path = rejected / "IMEX_SfloW2D.inp"
    text = path.read_text(encoding="ascii").replace("RHEOLOGY_FLAG=F", "RHEOLOGY_FLAG=T")
    path.write_text(text, encoding="ascii")
    log = run_command([str(solver)], rejected, "solver.log", expect_failure=True)
    if "requires all physical sources to be disabled" not in log:
        raise AssertionError(f"Unexpected rejection diagnostic:\n{log[-12000:]}")
    print("PASS: profile-aware transport, closed-domain conservation, Favre inlet budgets, dry-front advance and source restriction")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--generator", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    args = parser.parse_args()
    validate(args.solver.resolve(), args.generator.resolve(), args.workdir.resolve())


if __name__ == "__main__":
    main()
