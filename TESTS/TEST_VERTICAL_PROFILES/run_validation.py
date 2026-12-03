#!/usr/bin/env python3
"""Check uniform transport, Keim drag trajectories and incompatible configurations."""
import argparse
import csv
import math
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "EXAMPLES/EXAMPLE_BW_VERTICAL_PROFILES"))
from create_example import (EXAMPLE, LENGTH, DRAG_DT, DRAG_MAX_STEPS, prepare,
                            SPATIAL_LENGTH, WETDRY_CELLS, WETDRY_END, WETDRY_OUTPUT,
                            WETDRY_DT, wetdry_depth)

from validate_offgrid import Table, from_table, keim_boundary_fraction, kinetic_flux_from_table

CELLS = 400
FIELD_WIDTH = 20
CONSERVATION_TOLERANCE = 1.0e-8
DRAG_MOMENTUM_TOLERANCE = 3.0e-5


def run_command(command, directory, log_name, expect_failure=False, env=None, timeout=300):
    with (directory / log_name).open("w", encoding="utf-8") as log:
        process = subprocess.run(command, cwd=directory, stdout=log,
                                 stderr=subprocess.STDOUT, timeout=timeout, check=False, env=env)
    text = (directory / log_name).read_text(encoding="utf-8", errors="replace")
    if expect_failure:
        if process.returncode == 0:
            raise AssertionError("Unsupported profile/source combination was accepted")
        return text
    if process.returncode != 0:
        raise RuntimeError(f"{command[0]} failed in {directory}:\n{text[-12000:]}")
    return text


def read_output_manifest(directory, name):
    """Report the solver diagnostic even if a premature STOP returned zero."""
    path = directory / "OUTPUT" / name / "metadata/output_manifest.csv"
    if not path.is_file():
        log = directory / "solver.log"
        tail = log.read_text(encoding="utf-8", errors="replace")[-12000:] if log.is_file() else "(no solver.log)"
        raise RuntimeError(f"Solver did not produce {path}\n{tail}")
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def snapshot(root, name, index, cells=CELLS):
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
    if len(data) != cells:
        raise AssertionError(f"Expected {cells} cells in {paths[0]}")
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


def inlet_reference(directory):
    """Independent flux from prescribed uniform Favre discharge."""
    read = lambda key: parameter(directory, key)
    h, discharge = read("H_BCW%VALUE"), read("HU_BCW%VALUE")
    xs, t = read("XS_BCW%VALUE"), read("T_BCW%VALUE")
    pressure, gas_constant = read("PRES"), read("SP_GAS_CONST_A")
    density = 1.0 / (xs / read("RHO_S") + (1.0 - xs) * gas_constant * t / pressure)
    mass_flux = density * discharge
    u = discharge / h
    cp = xs * read("SP_HEAT_S") + (1.0 - xs) * read("SP_HEAT_A")
    rates = (mass_flux, mass_flux * t * cp, mass_flux * xs)
    ambient_density = pressure / (gas_constant * read("T_AMBIENT"))
    reduced_g = read("GRAV") * (density - ambient_density) / density
    lambda_minus = u - math.sqrt(reduced_g * h)
    if not lambda_minus > 0:
        raise AssertionError(f"Prescribed inlet is not supercritical: {lambda_minus}")
    print(f"uniform: U={u:.8g}, lambda-={lambda_minus:.8g}, inlet fluxes={rates}")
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
    manifest = read_output_manifest(directory, name)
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


def blend_velocity_products(omega, c1, c2, c3, b2, b3):
    """Expand first through third moments of blended normalized density and speed."""
    a = c1-1
    b = b2-1
    c = c2-1-b-2*a
    e = b3-1-3*b
    d = c3-b3-3*a-3*c
    return np.array([1+omega**2*a,
                     1+omega**2*(b+2*a)+omega**3*c,
                     1+omega**2*(3*b+3*a)+omega**3*(e+3*c)+omega**4*d])


def check_blended_energy_moments():
    """Compare the polynomial closure with direct products of normalized profiles."""
    rng = np.random.default_rng(20261202)
    worst = 0.0
    for _ in range(100):
        weights = rng.uniform(0.1, 2, 200)
        weights /= weights.sum()
        f = rng.uniform(0, 3, 200)
        f /= weights @ f
        density = rng.uniform(0.1, 4, 200)
        density /= weights @ density
        c1, c2, c3 = [weights @ (density*f**n) for n in (1, 2, 3)]
        b2, b3 = weights @ f**2, weights @ f**3
        for omega in (0, 0.01, 0.1, 0.5, 0.9, 0.99, 1):
            actual = blend_velocity_products(omega, c1, c2, c3, b2, b3)
            blended_f = 1+omega*(f-1)
            blended_density = 1+omega*(density-1)
            expected = np.array([weights @ (blended_density*blended_f**n) for n in (1, 2, 3)])
            worst = max(worst, np.max(np.abs(actual-expected)))
    if worst > 1e-13:
        raise AssertionError(f"Blended velocity-product mismatch: {worst}")
    print(f"PASS: 700 blended velocity-product checks, max error={worst:.3e}")


def activation_weight(h, h_min, h_transition):
    """Independent smoothstep with exact uniform and full branches."""
    if h<=h_min:
        return 0.
    if h>=h_transition:
        return 1.
    s = (h-h_min)/(h_transition-h_min)
    return s*s*(3-2*s)


def profile_energy_moments(table, h, u, t, x, rho, cp, *, component_flux=False):
    """Return horizontal momentum, kinetic energy and its advective flux.

    Independent isothermal air/particle diagnostic using raw table moments,
    without new prognostic variables. Optionally append each constituent
    mass flux, blended with the same normalized first product.
    """
    mass = h/np.sum(x/rho)
    uniform = mass*np.array([u, 0.5*u*u, 0.5*u**3])
    if table is None or h <= float(table.attrs["h_min"]):
        return np.r_[uniform, mass*u*x] if component_flux else uniform
    h_min = float(table.attrs["h_min"])
    h_full = h_min*float(table.attrs["transition_ratio"])
    coords = {"thickness": h, "speed": u, "temperature": t}
    q, flux, _, _ = from_table(table, h, u, t, x, rho, cp, coords)
    raw = np.array([q[1], 0.5*flux[1], kinetic_flux_from_table(table, h, u, x, rho, coords)])
    if h >= h_full:
        return np.r_[raw, flux[3:]] if component_flux else raw

    # Expand products of separately blended density and velocity.
    # First/second/third moments involve powers up to two/three/four.
    omega = activation_weight(h,h_min,h_full)
    c1, c2, c3 = raw/uniform
    b2 = table.get("bulk_f2", coords)
    b3 = table.get("bulk_f3", coords)
    moments = uniform*blend_velocity_products(omega, c1, c2, c3, b2, b3)
    if component_flux:
        j = mass*u*x
        return np.r_[moments, j+omega**2*(flux[3:]-j)]
    return moments


def drag_reference(directory, family, table, h):
    """Build the independent conservative momentum and kinetic-energy maps."""
    read = lambda key: parameter(directory, key)
    t, u0 = read("T_INIT"), read("U_INIT")
    alpha = read("SED_VOL_PERC")/100
    rho = np.array([read("RHO_S"), read("PRES")/(read("SP_GAS_CONST_A")*t)])
    cp = np.array([read("SP_HEAT_S"), read("SP_HEAT_A")])
    partial = rho*np.array([alpha, 1-alpha])
    density = partial.sum()
    x = partial/density
    mass = h*density
    solid = mass*x[0]
    energy = mass*t*(cp @ x)
    cf = read("RHEOLOGY%FRICTION_FACTOR")
    h_min = float(table.attrs["h_min"])
    h_full = h_min*float(table.attrs["transition_ratio"])
    nonuniform = family == "keim" and h > h_min

    def moments(u):
        selected = table if family == "keim" else None
        return profile_energy_moments(selected, h, u, t, x, rho, cp)[:2]

    lower = float(table.attrs["speed_min"]) if nonuniform else 0.0
    upper = float(table.attrs["speed_max"]) if nonuniform else 2*u0

    def speed_for_momentum(p):
        return brentq(lambda u: moments(u)[0]-p, lower, upper, xtol=1e-12)

    def advance(p):
        # The root must remain inside the certified domain; never clip it.
        u = brentq(lambda u: moments(u)[0]+DRAG_DT*density*cf*u*u-p,
                   lower, upper, xtol=1e-12)
        return u, moments(u)[0]

    p0, _ = moments(u0)
    if nonuniform and abs(p0-mass*u0) < 0.01*mass*u0:
        raise AssertionError("Drag fixture does not distinguish geometric and Favre momentum")
    before = np.array([mass, p0, 0, energy, solid])

    # The prescribed linear stress is defined for the full Keim closure.
    # Do not assign a resolved shear profile to the blended/uniform moments.
    shear_factor = None
    if nonuniform and h >= h_full:
        a = 30*h/float(table.attrs["ks"])
        d = keim_boundary_fraction(h, table.attrs)
        norm = (1+1/a)*np.log1p(a*d)-d
        shear_factor = ((1+1/(a*d))*np.log1p(a*d)-1)/norm

    def shear_transfer(p_old, p_new):
        if shear_factor is None:
            return None
        # Since dP/dt=-tau_b, the continuous shear transfer along the
        # same momentum path is integral U_bl(P) dP, independent of dt.
        return quad(lambda p: shear_factor*speed_for_momentum(p),
                    p_new, p_old, epsabs=1e-8, epsrel=1e-8)[0]

    return before, moments, speed_for_momentum, advance, shear_transfer, density*cf


def check_drag_trajectory(case, family, h, table):
    """Check all accepted steps and write local mechanical-energy diagnostics."""
    name = f"bw_drag_{family}"
    before, moments, inverse, advance, shear_transfer, drag = drag_reference(case, family, table, h)
    manifest = read_output_manifest(case, name)
    if [int(row["snapshot_index"]) for row in manifest] != list(range(DRAG_MAX_STEPS+1)):
        raise AssertionError("Unexpected drag output indices")
    times = np.array([float(row["time_seconds"]) for row in manifest])
    if not np.allclose(times, DRAG_DT*np.arange(DRAG_MAX_STEPS+1), rtol=0, atol=1e-10):
        raise AssertionError(f"Unexpected drag output times: {times}")

    initial = snapshot(case, name, 0)
    center = CELLS//2
    interior = slice(center-2, center+3)
    previous = np.asarray(initial)[interior, 2:]
    if not np.allclose(previous, before, rtol=1e-8, atol=1e-8):
        raise AssertionError(f"Initial conservative state mismatch: {family}, h={h}\n"
                             f"expected [M, Px, Py, E, Ms]: {before}\n"
                             f"observed: {previous}\n"
                             f"difference: {previous-before}")
    if any(row[2] <= 0.0 for row in initial):
        raise AssertionError("Moving-column drag test was not initially wet")
    p_reference = before[1]
    u0 = inverse(previous[2, 1])
    k0 = moments(u0)[1]
    fields = ("step", "time_s", "geometric_speed_m_s", "favre_speed_m_s", "C_M",
              "momentum_kg_per_m_s", "reference_speed_m_s", "reference_momentum_kg_per_m_s",
              "momentum_residual_kg_per_m_s", "kinetic_energy_J_m2", "kinetic_energy_loss_J_m2",
              "shear_transfer_J_m2", "energy_closure_residual_J_m2")
    records = [[0, 0, u0, previous[2, 1]/before[0], previous[2, 1]/(before[0]*u0),
                previous[2, 1], inverse(p_reference), p_reference, 0, k0, 0, None, None]]
    maximum_residual = 0.0

    for step in range(1, DRAG_MAX_STEPS+1):
        u_reference, p_reference = advance(p_reference)
        data = snapshot(case, name, step)
        if any(row[2] <= 0.0 for row in data):
            raise AssertionError("Moving-column drag test developed a dry cell")
        actual = np.asarray(data)[interior, 2:]
        scalar_indices = [0, 2, 3, 4]
        if not np.allclose(actual[:, scalar_indices], before[scalar_indices], rtol=1e-8, atol=1e-8):
            raise AssertionError(f"Drag changed a non-momentum inventory: {family}, h={h}, step={step}")
        if np.any(actual[:, 1] <= 0) or np.any(actual[:, 1] >= previous[:, 1]):
            raise AssertionError(f"Momentum did not decrease monotonically: {family}, h={h}, step={step}")
        speeds = np.array([inverse(p) for p in actual[:, 1]])
        residual = actual[:, 1]-previous[:, 1]+DRAG_DT*drag*speeds**2
        maximum_residual = max(maximum_residual, np.max(np.abs(residual)))
        # Retain the single-step tolerance and separately bound the
        # accumulated trajectory error by the sum of step tolerances.
        if np.any(np.abs(residual) > DRAG_MOMENTUM_TOLERANCE):
            raise AssertionError(f"Incorrect conservative drag residual: {residual}")
        if np.any(np.abs(actual[:, 1]-p_reference) > step*DRAG_MOMENTUM_TOLERANCE):
            raise AssertionError(f"Incorrect accumulated drag trajectory: {actual[:, 1]}, {p_reference}")
        p = actual[2, 1]
        u = speeds[2]
        kinetic = moments(u)[1]
        loss = k0-kinetic
        work = shear_transfer(records[0][5], p)
        closure_residual = None if work is None else loss-work
        records.append([step, times[step], u, p/before[0], p/(before[0]*u), p,
                        u_reference, p_reference, residual[2], kinetic, loss, work, closure_residual])
        previous = actual

    with (case / "drag_energy_budget.csv").open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream)
        writer.writerow(fields)
        writer.writerows(records)
    print(f"PASS: {family} h={h:g} m: {DRAG_MAX_STEPS} Newton steps, "
          f"U_after={records[-1][2]:.10g}, max momentum residual={maximum_residual:.5g}")
    print(f"  kinetic energy loss={records[-1][10]:.10g} J/m2, "
          f"resolved shear transfer={records[-1][11]}, closure residual={records[-1][12]}")


def validate_drag(solver, generator, workdir):
    """Test the actual solver's Newton source path in thin, blended and full regimes."""
    check_blended_energy_moments()
    table_path = workdir / "keim.nc"
    run_command([str(generator), str(EXAMPLE / "keim_drag.nml"), str(table_path)],
                workdir, "keim-generator.log")
    table = Table(table_path)
    for h in (0.05, 0.15, 0.6):
        for family in ("uniform", "keim"):
            case = workdir / f"drag_{family}_{h:g}"
            prepare(case, family, CELLS, "drag", h, DRAG_MAX_STEPS)
            if family == "keim":
                shutil.copyfile(table_path, case / "keim.nc")
            log = run_command([str(solver)], case, "solver.log",
                              env={**os.environ, "IMEX_TIMESTEP_DIAGNOSTICS": "1"})
            steps = re.findall(r"^TIMESTEP_DIAG step=.*accepted_dt=\s*([^\s]+)", log, re.M)
            if len(steps) != DRAG_MAX_STEPS or not np.allclose(
                    [float(dt) for dt in steps], DRAG_DT, rtol=0, atol=1e-12):
                raise AssertionError(f"Expected {DRAG_MAX_STEPS} accepted drag steps, got {steps}")
            check_drag_trajectory(case, family, h, table)

    for tag, old, new, diagnostic in (
        ("disabled", "RHEOLOGY_FLAG=T", "RHEOLOGY_FLAG=F",
         "Keim profiles require active quadratic basal resistance"),
        ("wrong-cf", "RHEOLOGY%FRICTION_FACTOR=0.01D0", "RHEOLOGY%FRICTION_FACTOR=0.02D0",
         "Keim friction coefficient differs from layer rheology"),
        ("explicit", "RHEOLOGY%RHEOLOGY_METHOD='NEWTON'", "RHEOLOGY%RHEOLOGY_METHOD='EXPLICIT'",
         "Keim profiles require quadratic resistance in a positive NEWTON group"),
        ("analytic", "RHEOLOGY%RHEOLOGY_METHOD='NEWTON'", "RHEOLOGY%RHEOLOGY_METHOD='ANALYTIC'",
         "Keim profiles require quadratic resistance in a positive NEWTON group"),
        ("slope", "CURVATURE_TERM_FLAG=F", "SLOPE_CORRECTION_FLAG=T,\n CURVATURE_TERM_FLAG=F",
         "Keim profiles require SLOPE_CORRECTION_FLAG=F"),
    ):
        case = workdir / f"drag_reject_{tag}"
        prepare(case, "keim", CELLS, "drag")
        shutil.copyfile(table_path, case / "keim.nc")
        path = case / "IMEX_SfloW2D.inp"
        content = path.read_text(encoding="ascii")
        if content.count(old) != 1:
            raise AssertionError(f"Missing unique rejection fixture field: {old}")
        path.write_text(content.replace(old, new), encoding="ascii")
        log = run_command([str(solver)], case, "solver.log", expect_failure=True)
        if diagnostic not in log:
            raise AssertionError(f"Unexpected rejection diagnostic for {tag}:\n{log[-12000:]}")
    print("PASS: Keim source activation restrictions")


def validate_wetdry(solver, table_path, workdir):
    """One closed moving Keim patch; no smooth-energy identity at dry fronts."""
    case = workdir/"wetdry_keim"
    prepare(case,"keim",WETDRY_CELLS,"wetdry")
    shutil.copyfile(table_path,case/"keim.nc")
    table = Table(case/"keim.nc")
    h_min = float(table.attrs["h_min"])
    h_full = h_min*float(table.attrs["transition_ratio"])
    log = run_command([str(solver)],case,"solver.log",
                      env={**os.environ,"IMEX_TIMESTEP_DIAGNOSTICS":"all"})
    records = re.findall(r"^TIMESTEP_DIAG step=(\d+) t=\s*(\S+) cfl_dt=\s*(\S+) accepted_dt=\s*(\S+)",
                         log,re.M)
    if not records:
        raise AssertionError("Missing wet/dry timestep evidence")
    steps = np.array([[float(r[1]),float(r[2]),float(r[3])] for r in records])
    t,cfl,dt = steps.T
    if ([int(r[0]) for r in records]!=list(range(1,len(records)+1))
            or not np.all(np.isfinite(steps)) or np.any(dt<=0) or np.any(t+dt<=t)
            or np.any(dt>cfl*(1+1e-10)) or np.any(dt>WETDRY_DT*(1+1e-10))
            or not np.allclose(t[1:],(t+dt)[:-1],rtol=0,atol=1e-10)
            or abs(t[0])>1e-10 or abs(t[-1]+dt[-1]-WETDRY_END)>1e-10):
        raise AssertionError("Invalid wet/dry timestep sequence")
    name = "bw_wetdry_keim"
    manifest = read_output_manifest(case,name)
    times = np.arange(round(WETDRY_END/WETDRY_OUTPUT)+1)*WETDRY_OUTPUT
    if ([int(r["snapshot_index"]) for r in manifest]!=list(range(len(times)))
            or not np.allclose([float(r["time_seconds"]) for r in manifest],times,rtol=0,atol=1e-10)):
        raise AssertionError("Wet/dry simulation did not reach all requested outputs")
    dx = SPATIAL_LENGTH/WETDRY_CELLS
    cp = np.array([parameter(case,"SP_HEAT_S"),parameter(case,"SP_HEAT_A")])
    pressure = parameter(case,"PRES")
    gas_constant = parameter(case,"SP_GAS_CONST_A")
    rho_s = parameter(case,"RHO_S")
    baseline = None
    prior_regime = None
    crossed = np.zeros(2,dtype=bool)
    initial_front = None
    report = case/"wetdry_summary.csv"
    with report.open("w",newline="",encoding="ascii") as stream:
        writer = csv.writer(stream)
        writer.writerow(("time_s","dry_cells","thin_cells","transition_cells","full_cells",
                         "front_m","max_h_m","min_active_speed_m_s","max_active_speed_m_s",
                         "mass_relative_error","thermal_relative_error","solid_relative_error",
                         "lower_threshold_crossings","upper_threshold_crossings",
                         "accepted_steps","min_dt_s","max_dt_s"))
        for index,time in enumerate(times):
            data = np.asarray(snapshot(case,name,index,cells=WETDRY_CELLS))
            mass,p,py,heat,solid = data[:,2:].T
            wet = mass>0
            if np.any(abs(py)>1e-10) or not np.any(wet) or np.all(wet):
                raise AssertionError("Expected an interior 1D patch with dry exterior")
            if wet[0] or wet[-1]:
                raise AssertionError("Patch reached a domain boundary")
            air = mass-solid
            temp = heat[wet]/(cp[0]*solid[wet]+cp[1]*air[wet])
            if not np.all(np.isfinite(temp)) or np.any(temp<=0):
                raise AssertionError("Invalid wet temperature")
            h = np.zeros(len(data))
            h[wet] = solid[wet]/rho_s+air[wet]*gas_constant*temp/pressure
            if not np.all(np.isfinite(h)) or np.any(h[wet]<=0):
                raise AssertionError("Invalid reconstructed depth")
            active = h>h_min
            speed = []
            for j in np.flatnonzero(active):
                temperature = heat[j]/(cp[0]*solid[j]+cp[1]*air[j])
                rho = np.array([rho_s,pressure/(gas_constant*temperature)])
                x = np.array([solid[j],air[j]])/mass[j]
                momentum = abs(p[j])
                # The production table is restricted to admissible moving states.
                # Locate an admissible inverse without evaluating a forbidden basal state.
                lo,hi = table.physical_axes["speed"]
                def value(u):
                    return profile_energy_moments(table,h[j],u,temperature,x,rho,cp)[0]-momentum
                # The raw basal bound is monotone in settling ratio for this
                # physical fixture. Find the first admissible speed if needed.
                def admissible(u):
                    try:
                        table.check_domain(dict(thickness=h[j],speed=u,temperature=temperature),x,rho)
                        return True
                    except ValueError:
                        return False
                if not admissible(hi):
                    raise AssertionError(f"No admissible active profile at cell {j}, t={time}")
                if not admissible(lo):
                    for _ in range(50):
                        mid = (lo+hi)/2
                        if admissible(mid):
                            hi = mid
                        else:
                            lo = mid
                    lo,hi = hi,table.physical_axes["speed"][-1]
                u = brentq(value,lo,hi,xtol=1e-11)
                if abs(value(u))>1e-8*max(1.,momentum):
                    raise AssertionError("Active wet/dry momentum inversion mismatch")
                speed.append(u)
            regime = np.select([~wet,h<=h_min,h<h_full],[0,1,2],default=3)
            counts = np.bincount(regime,minlength=4)
            if np.any(counts==0):
                raise AssertionError(f"Missing wet/dry activation regime at t={time}: {counts}")
            front = float(np.max(data[h>=0.01,0]))
            current = dx*np.asarray(inventory(data))
            if baseline is None:
                baseline = current
                initial_front = front
                expected = np.array([wetdry_depth(x) for x in data[:,0]])
                if not np.allclose(h,expected,rtol=1e-8,atol=1e-10):
                    raise AssertionError("Wet/dry initial depth differs from prescribed patch")
            errors = np.abs(current-baseline)/np.maximum(abs(baseline),1.)
            if np.max(errors)>CONSERVATION_TOLERANCE:
                raise AssertionError(f"Closed wet/dry inventory error at t={time}: {errors}")
            crossings = [0,0]
            if prior_regime is not None:
                for k,threshold in enumerate((2,3)):
                    crossings[k] = int(np.count_nonzero((regime>=threshold)!=(prior_regime>=threshold)))
                    crossed[k] |= crossings[k]>0
            prior_regime = regime
            writer.writerow((time,*counts,front,float(h.max()),min(speed),max(speed),*errors,
                             *crossings,len(dt),float(dt.min()),float(dt.max())))
            stream.flush()
    if front<=initial_front+dx or not np.all(crossed):
        raise AssertionError("Front advance or threshold crossing was not demonstrated")
    print(f"PASS: Keim wet/dry patch, front advanced {front-initial_front:g} m, "
          f"{len(dt)} accepted steps; closed inventories and both thresholds verified")


def validate(solver, generator, workdir):
    workdir.mkdir(parents=True, exist_ok=False)
    table_input = EXAMPLE.parent / "EXAMPLE_VERTICAL_PROFILES/cerminara.nml"
    table = workdir / "cerminara.nc"
    run_command([str(generator), str(table_input), str(table)], workdir, "generator.log")
    for scenario in ("closed", "inlet"):
        case = workdir / f"{scenario}_uniform"
        prepare(case, "uniform", CELLS, scenario)
        rates = inlet_reference(case) if scenario == "inlet" else None
        run_command([str(solver)], case, "solver.log")
        check_run(case, f"bw_{scenario}_uniform", scenario, rates)
        # Cerminara remains available to isolated generator and spatial tests,
        # but must not run a simulation with or without an arbitrary resistance.
        for active in (False, True):
            rejected = workdir / f"{scenario}_cerminara_rheology_{int(active)}"
            prepare(rejected, "cerminara", CELLS, scenario)
            shutil.copyfile(table, rejected / "cerminara.nc")
            if active:
                path = rejected / "IMEX_SfloW2D.inp"
                content = path.read_text(encoding="ascii").replace("RHEOLOGY_FLAG=F", "RHEOLOGY_FLAG=T")
                path.write_text(content, encoding="ascii")
            log = run_command([str(solver)], rejected, "solver.log", expect_failure=True)
            if "Cerminara profiles suspended pending a compatible resistance closure" not in log:
                raise AssertionError(f"Unexpected rejection diagnostic:\n{log[-12000:]}")
    print("PASS: uniform transport budgets and mandatory Cerminara setup rejection")
    validate_drag(solver, generator, workdir)
    validate_wetdry(solver, workdir/"keim.nc", workdir)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--generator", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    parser.add_argument("--wetdry-only",action="store_true",help="Run just the representative Keim wet/dry case")
    args = parser.parse_args()
    if args.wetdry_only:
        workdir = args.workdir.resolve()
        workdir.mkdir(parents=True,exist_ok=False)
        table_path = workdir/"keim.nc"
        run_command([str(args.generator.resolve()),str(EXAMPLE/"keim_drag.nml"),str(table_path)],
                    workdir,"keim-generator.log")
        validate_wetdry(args.solver.resolve(),table_path,workdir)
    else:
        validate(args.solver.resolve(), args.generator.resolve(), args.workdir.resolve())


if __name__ == "__main__":
    main()
