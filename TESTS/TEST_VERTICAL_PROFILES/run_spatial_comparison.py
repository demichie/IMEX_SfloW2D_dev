#!/usr/bin/env python3
"""Compare three vertical closures on a short, initially wet spatial perturbation."""
import argparse
import csv
import shutil
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

import run_validation  # Resolve the canonical example preparation module.
from create_example import (EXAMPLE, DRAG_DEPTH, SPATIAL_LENGTH, SPATIAL_END,
                            SPATIAL_OUTPUT, prepare)
from run_validation import (CELLS, parameter, snapshot, run_command,
                            read_output_manifest, profile_energy_moments)
from validate_offgrid import Table, text

FAMILIES = ("uniform", "keim_velocity", "keim")


def prepare_tables(generator, workdir, fixture=None, speed=20.0, temperature=300.0):
    """Generate the two Keim tables with identical axes and bulk fields."""
    full = workdir / "keim.nc"
    control = workdir / "keim_velocity.nc"
    if fixture is None:
        fixture = EXAMPLE / "keim_drag.nml"
    control_input = workdir / "keim_velocity.nml"
    content = fixture.read_text(encoding="ascii")
    if content.count("&keim_parameters\n") != 1:
        raise AssertionError("Unexpected Keim fixture namelist")
    control_input.write_text(content.replace("&keim_parameters\n",
                                             "&keim_parameters\n uniform_concentration=.true.\n"),
                             encoding="ascii")
    run_command([str(generator), str(fixture), str(full)], workdir, "keim-generator.log")
    run_command([str(generator), str(control_input), str(control)], workdir, "velocity-generator.log")
    tables = {"keim": Table(full), "keim_velocity": Table(control)}
    raw, vel = tables["keim"], tables["keim_velocity"]
    if text(raw.attrs["solid_profile"]) != "exponential" or text(vel.attrs["solid_profile"]) != "uniform_control":
        raise AssertionError("Incorrect Keim control metadata")
    if raw.axes.keys() != vel.axes.keys() or any(
            not np.array_equal(raw.axes[key], vel.axes[key]) for key in raw.axes):
        raise AssertionError("Comparison tables do not share identical coordinate nodes")
    for h in raw.axes["thickness"]:
        coords = {"thickness": h, "speed": speed, "temperature": temperature}
        for key in ("bulk_f1", "bulk_f2", "bulk_f3", "f_top"):
            if raw.get(key, coords) != vel.get(key, coords):
                raise AssertionError("Velocity-only control changed the bulk velocity profile")
        for power in (1, 2, 3):
            if vel.solid(f"solid_f{power}", 0, coords) != vel.get(f"bulk_f{power}", coords):
                raise AssertionError("Velocity-only constituent moment is not the bulk moment")
        if any(vel.solid(f"solid_{end}_factor", 0, coords) != 1 for end in ("bottom", "top")):
            raise AssertionError("Velocity-only control is not uniform in concentration")
    return tables


def reconstruct(row, read, table):
    """Recover isothermal layer scalars and geometric speed from a conservative snapshot."""
    x_position, _, mass, p, py, energy, solid = row
    if mass <= 0 or abs(py) > 1e-10 or p <= 0:
        raise AssertionError("Spatial comparison left its positive moving 1D domain")
    cp = np.array([read["SP_HEAT_S"], read["SP_HEAT_A"]])
    air = mass-solid
    temperature = energy/(cp[0]*solid+cp[1]*air)
    rho = np.array([read["RHO_S"], read["PRES"]/(read["SP_GAS_CONST_A"]*temperature)])
    composition = np.array([solid, air])/mass
    h = mass*np.sum(composition/rho)
    favre = p/mass

    def moments(u):
        return profile_energy_moments(table, h, u, temperature, composition, rho, cp)

    if table is None or h <= float(table.attrs["h_min"]):
        u = favre
    else:
        u = brentq(lambda value: moments(value)[0]-p, float(table.attrs["speed_min"]),
                   float(table.attrs["speed_max"]), xtol=1e-11)
    momentum, kinetic, flux = moments(u)
    if abs(momentum-p) > 1e-8*max(1.0, abs(p)):
        raise AssertionError("Independent momentum reconstruction failed")
    return [x_position, h, temperature, solid/mass, mass, p, u, favre, kinetic, flux]


def analyze(case, family, table, cells=CELLS, times=None, initial_speed=None,
            initial_temperature=None):
    name = f"bw_spatial_{family}"
    manifest = read_output_manifest(case, name)
    if times is None:
        times = np.arange(round(SPATIAL_END/SPATIAL_OUTPUT)+1)*SPATIAL_OUTPUT
    if [int(r["snapshot_index"]) for r in manifest] != list(range(len(times))):
        raise AssertionError(f"Unexpected spatial output indices: {family}")
    if not np.allclose([float(r["time_seconds"]) for r in manifest], times, rtol=0, atol=1e-10):
        raise AssertionError(f"Unexpected spatial output times: {family}")
    read = {key: parameter(case, key) for key in
            ("SP_HEAT_S", "SP_HEAT_A", "RHO_S", "PRES", "SP_GAS_CONST_A")}
    fields = ("x_m", "h_m", "temperature_K", "solid_mass_fraction", "mass_kg_m2",
              "momentum_kg_per_m_s", "geometric_speed_m_s", "favre_speed_m_s",
              "kinetic_energy_J_m2", "kinetic_flux_W_m")
    data = []
    with (case / "kinetic_fields.csv").open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream)
        writer.writerow(("time_s", *fields))
        for index, time in enumerate(times):
            # All cells must remain admissible, including those near the boundaries.
            frame = np.array([reconstruct(row, read, table) for row in snapshot(case, name, index, cells=cells)])
            if not np.all(np.isfinite(frame)):
                raise AssertionError("Nonfinite spatial diagnostic")
            writer.writerows((time, *row) for row in frame)
            data.append(frame)
    data = np.array(data)
    initial = data[0]
    expected_speed = parameter(case,"U_INIT") if initial_speed is None else initial_speed
    if not np.allclose(initial[:, 6], expected_speed, rtol=1e-8, atol=1e-8):
        raise AssertionError("Initial geometric speed differs from prescribed primitive")
    expected_temperature = parameter(case,"T_INIT") if initial_temperature is None else initial_temperature
    if not np.allclose(initial[:, 2], expected_temperature, rtol=1e-8, atol=1e-8):
        raise AssertionError("Initial temperature differs from prescribed primitive")
    central = (initial[:, 0] >= SPATIAL_LENGTH/4) & (initial[:, 0] <= 3*SPATIAL_LENGTH/4)
    if not np.any(central):
        raise AssertionError("No central control-volume cells")
    if initial_speed is None:
        evolved = np.max(np.abs(data[-1, central, 1]-initial[central, 1])) > 1e-4
    else:
        evolved = np.max(np.abs(data[-1, central, 6]-initial[central, 6])) > 1e-4
    if not evolved:
        raise AssertionError("Spatial perturbation did not evolve")
    print(f"PASS: {family} wet spatial comparison, {len(times)} outputs", flush=True)
    return times, data, central


def reject_outside_dem(solver, workdir):
    """A two-row raster ending below the computational y extent must fail."""
    case = workdir / "reject_dem_extent"
    prepare(case, "uniform", CELLS, "spatial", DRAG_DEPTH)
    dem = case / "DEM/topography_dem.asc"
    lines = dem.read_text(encoding="ascii").splitlines()
    # Pixel centers at y=-3,-2 m cannot cover the [0,1] m grid.
    lines[1] = "nrows 2"
    lines[3] = "yllcorner -3.5"
    lines.append(lines[-1])
    dem.write_text("\n".join(lines)+"\n", encoding="ascii")
    log = run_command([str(solver)], case, "solver.log", expect_failure=True)
    if "top edge > DEM upper limit" not in log:
        raise AssertionError(f"Unexpected DEM extent rejection:\n{log[-12000:]}")
    print("PASS: out-of-range multi-row DEM rejected")


def validate(solver, generator, workdir):
    workdir.mkdir(parents=True, exist_ok=False)
    tables = prepare_tables(generator, workdir)
    results = {}
    for family in FAMILIES:
        case = workdir / family
        prepare(case, family, CELLS, "spatial", DRAG_DEPTH)
        if family in tables:
            shutil.copyfile(workdir / f"{family}.nc", case / f"{family}.nc")
        run_command([str(solver)], case, "solver.log")
        results[family] = analyze(case, family, tables.get(family))
    times, baseline, central = results["uniform"]
    dx = SPATIAL_LENGTH/CELLS
    scalar_columns = [0, 1, 2, 3, 4, 6]
    for family in FAMILIES[1:]:
        data = results[family][1]
        if not np.allclose(data[0][:, scalar_columns], baseline[0][:, scalar_columns], rtol=1e-8, atol=1e-8):
            raise AssertionError(f"Initial physical primitives differ: {family}")
    velocity = results["keim_velocity"][1]
    if not np.allclose(velocity[0, :, 5], baseline[0, :, 5], rtol=1e-8, atol=1e-8):
        raise AssertionError("Uniform concentration changed initial momentum")
    if not np.all(velocity[0, :, 8] > baseline[0, :, 8]):
        raise AssertionError("Nonuniform speed must increase the uniform-density second moment")
    fields = ("family", "time_s", "central_mass_kg_per_m", "central_kinetic_energy_J_per_m",
              "max_depth_m", "min_geometric_speed_m_s", "max_geometric_speed_m_s",
              "max_abs_depth_difference_m", "max_abs_speed_difference_m_s",
              "max_abs_kinetic_flux_difference_W_m")
    with (workdir / "comparison.csv").open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        for family in FAMILIES:
            data = results[family][1]
            for i, time in enumerate(times):
                local, ref = data[i, central], baseline[i, central]
                writer.writerow((family, time, dx*local[:, 4].sum(), dx*local[:, 8].sum(),
                                 local[:, 1].max(), local[:, 6].min(), local[:, 6].max(),
                                 np.max(np.abs(local[:, 1]-ref[:, 1])),
                                 np.max(np.abs(local[:, 6]-ref[:, 6])),
                                 np.max(np.abs(local[:, 9]-ref[:, 9]))))
    print("PASS: common initial primitives, velocity-only control and three spatial trajectories")
    reject_outside_dem(solver, workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--generator", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    args = parser.parse_args()
    validate(args.solver.resolve(), args.generator.resolve(), args.workdir.resolve())


if __name__ == "__main__":
    main()
