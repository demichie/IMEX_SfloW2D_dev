#!/usr/bin/env python3
"""Closed mixed-gas Keim patches, homogeneous Newton trajectories and thread comparison."""
import argparse
import csv
import json
import os
import re
import shutil
import statistics
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.io import netcdf_file
from scipy.optimize import brentq

from run_validation import (EXAMPLE, prepare, run_command, read_output_manifest,
                            activation_weight, CONSERVATION_TOLERANCE,
                            DRAG_MOMENTUM_TOLERANCE, SPATIAL_LENGTH, WETDRY_CELLS,
                            WETDRY_END, WETDRY_OUTPUT, WETDRY_DT, wetdry_depth,
                            DRAG_DT, DRAG_MAX_STEPS, LENGTH)
from check_mixed_lookup import weights

# Gas-phase additional fractions in catalog order. The remaining gas is air.
CATALOGS = {
    "air": (),
    "h2o": ("H2O",),
    "co2": ("CO2",),
    "ternary": ("H2O", "CO2"),
}
GAS_CONSTANTS = {"H2O": 461.52, "CO2": 188.92}
GAS_HEATS = {"H2O": 1850.0, "CO2": 850.0}
ALPHA = 0.0005
TEMPERATURE = 450.0
SPEED = 20.0
DEPTH = 0.6
DRAG_CELLS = 64
THREADS = (1, 4)
TIMESTEP_PATTERN = re.compile(
    r"^TIMESTEP_DIAG step=(\d+) t=\s*(\S+) cfl_dt=\s*(\S+) accepted_dt=\s*(\S+)", re.M)
NEWTON_PATTERN = re.compile(
    r"^LIE_NEWTON_WITNESS group=(\d+) solved_cells=(\d+) total_iterations=(\d+)", re.M)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def replace_once(content, old, new):
    check(content.count(old) == 1, f"Expected one input fragment: {old}")
    return content.replace(old, new)


class Reference:
    """Independent conservative momentum map from the generated nominal and upper fields."""

    def __init__(self, path, catalog):
        self.catalog = catalog
        self.ng = len(catalog)
        with netcdf_file(path, "r", mmap=False) as nc:
            self.attrs = dict(nc._attributes)
            check(int(self.attrs["n_solid"]) == 1, "Expected one solid class")
            check(int(self.attrs["settling_n_add_gas"]) == self.ng, "Gas count mismatch")
            self.temp = nc.variables["temperature"][:].copy()
            self.h = nc.variables["thickness"][:].copy()
            self.q = nc.variables["settling_ratio"][:].copy()
            self.nominal = nc.variables["settling_speed_1"][:].copy()
            self.upper = nc.variables["settling_speed_upper_1"][:].copy()
            self.first = RegularGridInterpolator((self.q, self.h), nc.variables["solid_first"][:].copy())
            self.bound = RegularGridInterpolator((self.q, self.h), nc.variables["basal_bound"][:].copy())
        self.subdivisions = int(self.attrs["settling_composition_subdivisions"])
        vertices = [(a, b) for a in range(self.subdivisions+1)
                    for b in range(self.subdivisions-a+1 if self.ng == 2 else 1)]
        self.packed = {vertex: k for k, vertex in enumerate(vertices)}
        self.r = np.array([GAS_CONSTANTS[g] for g in catalog] + [float(self.attrs["air_gas_constant"])])
        self.cp = np.array([float(self.attrs["cp_s_1"])] + [GAS_HEATS[g] for g in catalog] + [998.0])
        self.rs = float(self.attrs["rho_s_1"])
        self.pressure = float(self.attrs["pressure"])
        self.cf = float(self.attrs["cf"])
        self.h_min = float(self.attrs["h_min"])
        self.h_full = self.h_min*float(self.attrs["transition_ratio"])
        self.u_min = float(self.attrs["speed_min"])
        self.u_max = float(self.attrs["speed_max"])

    def terminal(self, t, y):
        check(self.temp[0] <= t <= self.temp[-1], "Active temperature outside table")
        j = min(len(self.temp)-2, max(0, np.searchsorted(self.temp, t, side="right")-1))
        f = (t-self.temp[j])/(self.temp[j+1]-self.temp[j])
        if self.ng == 0:
            return tuple(float((1-f)*field[j]+f*field[j+1]) for field in (self.nominal, self.upper))
        v, w = weights(y, self.subdivisions, self.packed)
        return tuple(float((1-f)*(field[j, v] @ w)+f*(field[j+1, v] @ w))
                     for field in (self.nominal, self.upper))

    def inventories(self, h, t, y):
        """Conservative masses of solid, additional gases and residual air per unit area."""
        gas = np.r_[y, 1-y.sum()]
        rc = self.pressure/(t*(gas @ self.r))
        return np.r_[h*ALPHA*self.rs, h*(1-ALPHA)*rc*gas]

    def scalars(self, masses, heat):
        t = heat/(masses @ self.cp)
        volumes = masses[1:]*self.r*t/self.pressure
        h = masses[0]/self.rs+volumes.sum()
        return h, t, volumes.sum()

    def momentum(self, h, u, t, masses, *, uniform=False, domain=True):
        total = masses.sum()
        if uniform or h <= self.h_min:
            return total*u
        check(h <= self.h[-1] and self.u_min <= u <= self.u_max, "Active depth/speed outside table")
        y = masses[1:-1]/masses[1:].sum()
        ws, upper = self.terminal(t, y)
        if domain:
            b = max(self.bound([[ws/u, h]])[0], self.bound([[upper/u, h]])[0])
            check(masses[0]/(self.rs*h)*b <= float(self.attrs["max_solid_volume_fraction"]),
                  "Active basal volume bound exceeded")
        first = self.first([[ws/u, h]])[0]
        omega = activation_weight(h, self.h_min, self.h_full)
        rc = masses[1:].sum()/(h-masses[0]/self.rs)
        # Integrate the solid volume moment and the remaining gas volume
        # at its aggregate density. All gas species share that volume profile.
        return u*(total + masses[0]/self.rs*(self.rs-rc)*omega**2*(first-1))

    def inverse(self, h, p, t, masses, *, uniform=False):
        if uniform or h <= self.h_min:
            return p/masses.sum()
        u = brentq(lambda value: self.momentum(h, value, t, masses, domain=False)-p,
                   self.u_min, self.u_max, xtol=1e-11)
        check(abs(self.momentum(h, u, t, masses)-p) <= 1e-8*max(1.0, abs(p)),
              "Independent momentum reconstruction failed")
        return u


def generate(solver_generator, root, label, catalog):
    """Use one example generator configuration; specialize only its gas catalog."""
    content = (EXAMPLE/"keim_mixture.nml").read_text(encoding="ascii")
    if len(catalog) != 2:
        content = replace_once(content, "n_add_gas=2, n_composition=10",
                               f"n_add_gas={len(catalog)}, n_composition={10 if catalog else 0}")
        content = content.split("&gas_species\n")[0]
        if catalog:
            content += ("&gas_species\n sp_gas_const_g="+",".join(str(GAS_CONSTANTS[g]) for g in catalog)
                        +"\n gas_viscosity_model="+",".join(repr(g) for g in catalog)+"\n/\n")
    directory = root/"tables"/label
    directory.mkdir(parents=True)
    namelist = directory/"keim.nml"
    table = directory/"keim.nc"
    namelist.write_text(content, encoding="ascii")
    run_command([str(solver_generator), str(namelist), str(table)], directory, "generator.log", timeout=600)
    return table, Reference(table, catalog)


def initial_gas(catalog, x=None):
    """Positive interior mixtures with a compact smooth composition perturbation."""
    bump = 0.0
    if x is not None and abs(x-163.0) < 8.0:
        bump = 0.5*(1+np.cos(np.pi*(x-163.0)/8.0))
    return np.array([0.20+0.07*bump if g == "H2O" else 0.18-0.05*bump for g in catalog])


def prepare_case(case, table, ref, scenario, uniform):
    """Write supported conservative text initialization; no solver is run here."""
    family = "uniform" if uniform else "keim"
    drag = scenario == "drag"
    cells = DRAG_CELLS if drag else WETDRY_CELLS
    masses0 = ref.inventories(DEPTH, TEMPERATURE, initial_gas(ref.catalog))
    west = DEPTH*ref.momentum(DEPTH, SPEED, TEMPERATURE, masses0, uniform=uniform)/masses0.sum()
    if drag:
        prepare(case, family, cells, "drag", DEPTH, DRAG_MAX_STEPS,
                homogeneous=True, west_discharge=west, temperature=TEMPERATURE)
        length = LENGTH
    else:
        prepare(case, family, cells, "wetdry", DEPTH, temperature=TEMPERATURE)
        length = SPATIAL_LENGTH
    if not uniform:
        shutil.copyfile(table, case/"keim.nc")
    dx = length/cells
    positions = (np.arange(cells)+0.5)*dx
    data = np.zeros((cells, 7+ref.ng))
    data[:, 0] = positions
    # The solver uses dy=1 m for a single computational row, independently of dx.
    # The shared example template sets Y0=0, so its transverse cell center is 0.5 m.
    data[:, 1] = 0.5
    for j, x in enumerate(positions):
        h = DEPTH if drag else wetdry_depth(x, DEPTH)
        if h == 0:
            continue
        y = initial_gas(ref.catalog, None if drag else x)
        # Thermal perturbation is compact and leaves the homogeneous core unchanged.
        t = TEMPERATURE
        if not drag and abs(x-163.0)<8.0:
            t += 10.0*0.5*(1+np.cos(np.pi*(x-163.0)/8.0))
        masses = ref.inventories(h, t, y)
        data[j, 2:] = [masses.sum(), ref.momentum(h, SPEED, t, masses, uniform=uniform),
                       0.0, t*(masses @ ref.cp), *masses[:-1]]
    initial = case/"INITIAL_CONDITIONS/initial_0000.q_2d"
    with initial.open("w", encoding="ascii") as stream:
        np.savetxt(stream, data, fmt="%25.16E")
        stream.write("\n")
    (case/"INITIAL_CONDITIONS/thickness.asc").unlink()
    inp = case/"IMEX_SfloW2D.inp"
    content = inp.read_text(encoding="ascii")
    # The solver defaults to SERIAL_FLAG=T and would override OMP_NUM_THREADS.
    content = replace_once(content, "&RUN_PARAMETERS\n", "&RUN_PARAMETERS\n SERIAL_FLAG=F,\n")
    content = replace_once(content, "'INITIAL_CONDITIONS/thickness.asc'", "'INITIAL_CONDITIONS/initial_0000.q_2d'")
    content, count = re.subn(r"(?m)^&INITIAL_PARAMETERS\n[^/]*^/\n", "", content)
    check(count == 1, "Expected one raster initialization group")
    content = replace_once(content, "N_ADD_GAS=0", f"N_ADD_GAS={ref.ng}")
    content = replace_once(content, "LIMITER=1 1 1 1 1", "LIMITER="+ " ".join(["1"]*(5+ref.ng)))
    content, count = re.subn(r"(?m)^ KIN_VISC_A=[^\n]*\n",
                             " SUTHERLAND_FLAG=T,\n muRef_Suth=1.716e-5,\n Tref_Suth=273.15,\n S_mu=110.4,\n", content)
    check(count == 1, "Expected one viscosity input")
    if ref.ng:
        gas = (" SP_GAS_CONST_G="+",".join(str(GAS_CONSTANTS[g]) for g in ref.catalog)+",\n"
               " SP_HEAT_G="+",".join(str(GAS_HEATS[g]) for g in ref.catalog)+",\n"
               " GAS_VISCOSITY_MODEL="+",".join(repr(g) for g in ref.catalog)+",\n")
        content = replace_once(content, "&GAS_TRANSPORT_PARAMETERS\n", "&GAS_TRANSPORT_PARAMETERS\n"+gas)
        for side, marker in (("W", "&WEST_BOUNDARY_CONDITIONS\n"), ("E", "&EAST_BOUNDARY_CONDITIONS\n")):
            boundary = ""
            for i, mass in enumerate(masses0[1:-1], 1):
                flag = 0 if drag and side == "W" else 1
                value = mass/masses0.sum() if flag == 0 else 0.0
                boundary += f" XG_BC{side}({i})%FLAG={flag},\n XG_BC{side}({i})%VALUE={value:.17g},\n"
            content = replace_once(content, marker, marker+boundary)
    if drag:
        content, count = re.subn(r"(?m)^ XS_BCW%VALUE=[^\n]*\n",
                                 f" XS_BCW%VALUE={masses0[0]/masses0.sum():.17g},\n", content)
        check(count == 1, "Missing solid inlet")
    inp.write_text(content, encoding="ascii")
    name = f"bw_{'drag' if drag else 'wetdry'}_{family}"
    return name, data, dx


def snapshot(case, name, index, shape):
    paths = list((case/"OUTPUT"/name/"snapshots").glob(f"{index:04d}_t_*/{name}_{index:04d}.q_2d"))
    check(len(paths) == 1, f"Missing or ambiguous snapshot {index}: {paths}")
    data = np.loadtxt(paths[0])
    check(data.shape == shape and np.all(np.isfinite(data)), f"Invalid snapshot {paths[0]}")
    return data


def check_timestep(log, scenario):
    records = TIMESTEP_PATTERN.findall(log)
    check(bool(records), "Missing timestep diagnostics")
    steps = np.array([[float(r[1]), float(r[2]), float(r[3])] for r in records])
    t, cfl, dt = steps.T
    end = DRAG_DT*DRAG_MAX_STEPS if scenario == "drag" else WETDRY_END
    cap = DRAG_DT if scenario == "drag" else WETDRY_DT
    check([int(r[0]) for r in records] == list(range(1, len(records)+1))
          and np.all(np.isfinite(steps)) and np.all(dt > 0) and np.all(t+dt > t)
          and np.all(dt <= cfl*(1+1e-10)) and np.all(dt <= cap*(1+1e-10))
          and np.allclose(t[1:], (t+dt)[:-1], rtol=0, atol=1e-10)
          and abs(t[0]) <= 1e-10 and abs(t[-1]+dt[-1]-end) <= 1e-10,
          "Invalid accepted timestep sequence")
    if scenario == "drag":
        check(len(dt) == DRAG_MAX_STEPS and np.allclose(dt, DRAG_DT, rtol=0, atol=1e-12),
              "Homogeneous Newton fixture requires its fixed time grid")
    witnesses = np.array(NEWTON_PATTERN.findall(log), dtype=int)
    check(witnesses.shape == (len(steps), 3) and np.all(witnesses[:, 0] == 1)
          and np.all(witnesses[:, 1] > 0) and np.all(witnesses[:, 2] >= witnesses[:, 1]),
          "Missing or invalid Newton witness")
    return steps, witnesses


def analyze(case, name, initial, dx, ref, scenario, uniform, steps):
    drag = scenario == "drag"
    interval = DRAG_DT if drag else WETDRY_OUTPUT
    count = DRAG_MAX_STEPS if drag else round(WETDRY_END/WETDRY_OUTPUT)
    manifest = read_output_manifest(case, name)
    times = interval*np.arange(count+1)
    check([int(r["snapshot_index"]) for r in manifest] == list(range(count+1))
          and np.allclose([float(r["time_seconds"]) for r in manifest], times, rtol=0, atol=1e-10),
          "Incorrect output times")
    frames, records = [], []
    baseline = None
    worst_drag = 0.0
    center = len(initial)//2
    core = slice(center-2, center+3)
    p_ref = initial[center, 3]
    m_ref = np.r_[initial[center, 6:], initial[center, 2]-initial[center, 6:].sum()]
    rho_ref = m_ref.sum()/DEPTH
    previous = None
    front0 = None
    final_front = None

    for index, t_out in enumerate(times):
        data = snapshot(case, name, index, initial.shape)
        frames.append(data)
        mass, p, py, heat = data[:, 2:6].T
        stored = data[:, 6:]
        ambient = mass-stored.sum(axis=1)
        masses = np.column_stack((stored, ambient))
        wet = mass > 0
        check(np.all(mass >= 0) and np.all(stored >= 0) and np.all(ambient >= 0)
              and np.all(heat[wet] > 0) and np.all(data[~wet, 2:] == 0)
              and np.all(np.abs(py) <= 1e-10), "Inadmissible conservative snapshot")
        if index == 0:
            # Keep the original tolerances, but distinguish geometry from the state.
            for columns, label in ((slice(0, 2), "coordinates"), (slice(2, None), "conservative state")):
                actual, expected = data[:, columns], initial[:, columns]
                bad = ~np.isclose(actual, expected, rtol=1e-8, atol=1e-10)
                if np.any(bad):
                    cell, component = np.argwhere(bad)[0]
                    column = component + columns.start
                    raise AssertionError(
                        f"{case}: initial {label} changed at cell {cell+1}, column {column+1}: "
                        f"expected={expected[cell, component]:.17e}, actual={actual[cell, component]:.17e}")
        h = np.zeros(len(data))
        u = np.zeros(len(data))
        temperatures = np.zeros(len(data))
        for j in np.flatnonzero(wet):
            h[j], temperatures[j], _ = ref.scalars(masses[j], heat[j])
            check(h[j] > 0 and temperatures[j] > 0, "Invalid reconstructed scalar state")
            u[j] = ref.inverse(h[j], abs(p[j]), temperatures[j], masses[j], uniform=uniform)
        active = h > ref.h_min
        regimes = np.bincount(np.select([~wet, h <= ref.h_min, h < ref.h_full],
                                       [0, 1, 2], default=3), minlength=4)
        inventory = dx*np.r_[mass.sum(), heat.sum(), masses.sum(axis=0)]
        if baseline is None:
            baseline = inventory
        errors = abs(inventory-baseline)/np.maximum(abs(baseline), 1.0)
        if drag:
            check(np.all(wet), "Homogeneous drag lost wet cells")
            scalar_cols = [2, 4, 5, *range(6, data.shape[1])]
            check(np.allclose(data[core][:, scalar_cols], initial[core][:, scalar_cols],
                              rtol=1e-8, atol=1e-10), "Newton changed non-momentum core inventories")
            if index:
                # The actual Lie/Newton step must satisfy the prescribed
                # conservative drag law, not a velocity-based surrogate.
                dt = steps[index-1, 2]
                speed_ref = brentq(lambda value:
                    ref.momentum(DEPTH, value, TEMPERATURE, m_ref, uniform=uniform)
                    + dt*rho_ref*ref.cf*value**2-p_ref, ref.u_min, ref.u_max, xtol=1e-12)
                p_ref = ref.momentum(DEPTH, speed_ref, TEMPERATURE, m_ref, uniform=uniform)
                residual = p[core]-previous+dt*rho_ref*ref.cf*u[core]**2
                worst_drag = max(worst_drag, float(np.max(abs(residual))))
                check(np.all(p[core] > 0) and np.all(p[core] < previous)
                      and np.max(abs(residual)) <= DRAG_MOMENTUM_TOLERANCE
                      and np.max(abs(p[core]-p_ref)) <= index*DRAG_MOMENTUM_TOLERANCE,
                      "Incorrect conservative Newton drag trajectory")
            previous = p[core].copy()
        else:
            check(np.any(wet) and not wet[0] and not wet[-1] and np.all(regimes > 0),
                  "Patch left the closed domain or lost an activation regime")
            check(np.max(errors) <= CONSERVATION_TOLERANCE, f"Closed inventory errors: {errors}")
            final_front = float(data[h >= 0.01, 0].max())
            if front0 is None:
                front0 = final_front
        records.append([float(t_out), *regimes, float(h.max()), float(u[active].min()),
                        float(u[active].max()), *inventory, *errors, worst_drag])

    if not drag:
        check(final_front > front0+dx, "Closed patch failed to advance")
        if ref.ng:
            # Each species shares the gas-volume profile. Track its
            # conservative excess (or deficit) over the background gas
            # composition, rather than forming ratios in almost-dry cells.
            background = initial_gas(ref.catalog)
            centroids = []
            for frame in (frames[0], frames[-1]):
                gas_mass = frame[:, 2]-frame[:, 6]
                excess = frame[:, 7:]-gas_mass[:, None]*background
                integral = excess.sum(axis=0)
                check(np.all(abs(integral) > 1e-6), "Missing gas composition perturbation")
                centroids.append(frame[:, 0] @ excess/integral)
            advance = centroids[1]-centroids[0]
            check(np.all(advance > dx/2), f"Gas composition perturbation did not advance: {advance}")
            with (case/"gas_perturbation.csv").open("w", newline="", encoding="ascii") as stream:
                writer = csv.writer(stream)
                writer.writerow(("species", "initial_centroid_m", "final_centroid_m", "advance_m"))
                writer.writerows(zip(ref.catalog, *centroids, advance))
    names = ["total_mass", "sensible_heat", "solid_mass", *ref.catalog, "air_mass"]
    with (case/"conservation_and_drag.csv").open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream)
        writer.writerow(["time_s", "dry", "thin", "transition", "full", "max_h", "min_active_u", "max_active_u",
                         *names, *[n+"_relative_error" for n in names], "max_newton_momentum_residual"])
        writer.writerows(records)
    return np.asarray(frames), worst_drag


def execute(solver, root, label, table, ref, scenario, uniform, threads, repeat, prepare_only=False):
    case = root/label/scenario/f"r{repeat}_t{threads}"
    name, initial, dx = prepare_case(case, table, ref, scenario, uniform)
    if prepare_only:
        return None
    env = {**os.environ, "OMP_NUM_THREADS": str(threads), "OMP_DYNAMIC": "FALSE",
           "OMP_PROC_BIND": "close", "OMP_PLACES": "cores", "OPENBLAS_NUM_THREADS": "1",
           "IMEX_TIMESTEP_DIAGNOSTICS": "all", "IMEX_NEWTON_WITNESS": "1"}
    start = perf_counter()
    log = run_command([str(solver)], case, "solver.log", env=env, timeout=600)
    elapsed = perf_counter()-start
    team = re.search(r"number of threads used\s+(\d+)\b", log)
    check(team is not None, f"{case}: missing solver OpenMP thread diagnostic")
    check(int(team[1]) == threads,
          f"{case}: requested {threads} OpenMP threads, solver reported {team[1]}")
    steps, witness = check_timestep(log, scenario)
    frames, residual = analyze(case, name, initial, dx, ref, scenario, uniform, steps)
    row = dict(case=label, scenario=scenario, repetition=repeat, requested_threads=threads, observed_threads=int(team[1]),
               wall_seconds=elapsed, accepted_steps=len(steps), newton_cells=int(witness[:, 1].sum()),
               newton_iterations=int(witness[:, 2].sum()), max_drag_residual=residual)
    print(f"PASS: {label}/{scenario}, {threads} threads requested, {len(steps)} steps, {elapsed:.3f}s", flush=True)
    return frames, steps, witness, row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--generator", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    parser.add_argument("--repetitions", type=int, default=1)
    parser.add_argument("--prepare-only", action="store_true", help="Generate tables and ternary patch input only")
    args = parser.parse_args()
    check(args.repetitions >= 1, "Positive repetition count required")
    root = args.workdir.resolve()
    root.mkdir(parents=True, exist_ok=False)
    if args.prepare_only:
        table, ref = generate(args.generator.resolve(), root, "ternary", CATALOGS["ternary"])
        execute(args.solver.resolve(), root, "ternary", table, ref, "patch", False, 1, 1, prepare_only=True)
        print(f"Prepared {root/'ternary/patch/r1_t1'}")
        return
    tables = {label: generate(args.generator.resolve(), root, label, catalog)
              for label, catalog in CATALOGS.items()}
    cases = [(label, label, False) for label in CATALOGS] + [("ternary_uniform", "ternary", True)]
    rows = []
    baseline = {}
    for repeat in range(1, args.repetitions+1):
        for label, catalog, uniform in (cases if repeat%2 else reversed(cases)):
            table, ref = tables[catalog]
            for scenario in (("patch",) if uniform else ("drag", "patch")):
                for threads in (THREADS if repeat%2 else reversed(THREADS)):
                    frames, steps, witness, row = execute(args.solver.resolve(), root, label, table, ref,
                                                          scenario, uniform, threads, repeat)
                    key = (label, scenario)
                    if key not in baseline:
                        baseline[key] = (frames, steps, witness)
                    else:
                        old_frames, old_steps, old_witness = baseline[key]
                        check(np.array_equal(steps, old_steps) and np.array_equal(witness, old_witness),
                              f"Thread-dependent timesteps/Newton work: {key}")
                        check(np.allclose(frames, old_frames, rtol=1e-12, atol=1e-12),
                              f"Thread-dependent conservative fields: {key}")
                    rows.append(row)
                    with (root/"timings.csv").open("w", newline="", encoding="ascii") as stream:
                        writer = csv.DictWriter(stream, fieldnames=list(row))
                        writer.writeheader()
                        writer.writerows(rows)

    summary = {}
    for label, scenario in baseline:
        medians = {str(n): statistics.median(r["wall_seconds"] for r in rows
                   if r["case"] == label and r["scenario"] == scenario and r["requested_threads"] == n)
                   for n in THREADS}
        summary[f"{label}/{scenario}"] = {"median_wall_seconds": medians,
                                         "speedup_1_to_4": medians["1"]/medians["4"]}
    for n in map(str, THREADS):
        summary[f"ternary_patch_keim_over_uniform_{n}"] = (
            summary["ternary/patch"]["median_wall_seconds"][n]
            /summary["ternary_uniform/patch"]["median_wall_seconds"][n])
    (root/"timing_summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="ascii")
    print("PASS: mixed-gas closed inventories, Newton drag and 1/4-thread comparison")


if __name__ == "__main__":
    main()
