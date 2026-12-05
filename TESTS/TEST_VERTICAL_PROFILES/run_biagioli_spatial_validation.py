#!/usr/bin/env python3
"""Execute exactly the seven fixed Biagioli spreading trajectories and check the scientific protocol."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import time

import numpy as np
from netCDF4 import Dataset

ROOT = Path(__file__).resolve().parents[2]
from prepare_biagioli_s1 import CP, END, LENGTH, OUTPUT, RHO, T0, TG, initial_depth, prepare

sys.path.insert(0, str(ROOT / "TESTS/TEST_BINARY_RESTART"))
from test_runout_restart import records

NAME = "biagioli_s1"
TIMES = np.arange(0, END + OUTPUT, OUTPUT, dtype=float)
RTOL = 1e-10
ATOL = 1e-12
MATRIX = (("dx4", 4, 1), ("dx2", 2, 1), ("dx1", 1, 1),
          ("omp2", 2, 2), ("omp4", 2, 4), ("omp8", 2, 8),
          ("restart", 2, 1))


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def checkpoint(path, cells, expected_time, index):
    """Use the existing gfortran restart record reader; read canonical inventories."""
    p = records(path)
    dims = struct.unpack("<10i", p[1])
    require(dims[:5] == (cells, 1, 4, 0, 0) and dims[-1] == 1,
            f"{path}: unexpected pure-lava layout {dims}")
    require(abs(struct.unpack("<5d", p[3])[0] - expected_time) <= 1e-8,
            f"{path}: checkpoint time mismatch")
    require(struct.unpack_from("<i", p[4])[0] == index + 1,
            f"{path}: checkpoint index mismatch")
    q = np.frombuffer(p[5], dtype="<f8").reshape(cells, 4).copy()
    hd = np.frombuffer(p[-2], dtype="<f8").copy()
    ed = np.frombuffer(p[-1], dtype="<f8").copy()
    require(hd.shape == ed.shape == (cells,), f"{path}: bad deposit extent")
    state = np.column_stack((q, hd, ed))
    require(np.isfinite(state).all(), f"{path}: nonfinite canonical inventory")
    require((state[:, [0, 3, 4, 5]] >= 0).all(), f"{path}: negative mass or heat")
    require(np.all(q[q[:, 0] == 0] == 0), f"{path}: nonzero dry mobile inventory")
    require(np.all(q[q[:, 0] > 0, 3] > 0), f"{path}: zero wet mobile heat")
    require(np.array_equal(hd > 0, ed > 0), f"{path}: inconsistent deposit inventory")
    return state


def nc_field(dataset, name, count, cells):
    var = dataset[name]
    require(var.dimensions == ("time", "y", "x"), f"Unexpected dimensions of {name}")
    require(var.shape == (count, 2, cells), f"Unexpected shape of {name}: {var.shape}")
    raw = var[:]
    require(not np.ma.getmaskarray(raw).any(), f"Masked data in {name}")
    a = np.asarray(raw)
    require(np.isfinite(a).all(), f"Nonfinite NetCDF field {name}")
    require(np.array_equal(a[:, 0, :], a[:, 1, :]), f"Degenerate row differs in {name}")
    return a[:, 0, :]


def read_run(case, dx, resumed):
    cells = LENGTH // dx
    out = case / "OUTPUT" / NAME
    start = 13 if resumed else 0
    indices = list(range(start, len(TIMES)))
    with (out / "metadata/output_manifest.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    require([int(r["snapshot_index"]) for r in rows] == indices,
            f"{case.name}: output indices do not reach 240 s")
    np.testing.assert_allclose([float(r["time_seconds"]) for r in rows],
                               TIMES[start:], rtol=0, atol=1e-8)
    states = np.stack([checkpoint(out / "restart" / f"checkpoint_{i}.bin",
                                  cells, TIMES[i], i) for i in indices])
    with Dataset(out / "fields" / f"{NAME}.nc") as nc:
        t = nc["time"][:]
        require(not np.ma.getmaskarray(t).any(), "Masked output time")
        np.testing.assert_allclose(t, TIMES[start:], rtol=0, atol=1e-8)
        depth = nc_field(nc, "h", len(indices), cells)
        mass = nc_field(nc, "mass", len(indices), cells)
        hd = nc_field(nc, "deposit_tot", len(indices), cells)
        td = nc_field(nc, "deposit_temperature", len(indices), cells)
        tm = nc_field(nc, "T", len(indices), cells)
        for name in ("u", "v", "b"):
            nc_field(nc, name, len(indices), cells)
    require((depth >= 0).all() and (td >= 0).all() and (tm > 0).all(),
            f"{case.name}: invalid NetCDF physical state")
    np.testing.assert_allclose(depth, states[:, :, 0] / RHO, rtol=RTOL, atol=ATOL)
    np.testing.assert_allclose(mass, states[:, :, 0], rtol=RTOL, atol=ATOL)
    np.testing.assert_allclose(hd, states[:, :, 4], rtol=RTOL, atol=ATOL)
    wet = states[:, :, 4] > 0
    expected_td = states[:, :, 5][wet] / (RHO * CP * states[:, :, 4][wet])
    np.testing.assert_allclose(td[wet], expected_td, rtol=8*np.finfo(float).eps, atol=1e-12)
    require(np.all(td[~wet] == 0), f"{case.name}: nonzero absent-deposit temperature")
    # Exact canonical comparison, not reconstruction from rounded text/NetCDF.
    final = checkpoint(out / "restart/restart.bin", cells, END, len(TIMES) - 1)
    require(np.array_equal(final, states[-1]), f"{case.name}: rolling checkpoint differs")
    return states, td


def check_timesteps(log, start, dx, threads):
    require(re.search(r"Parallel run: number of threads used\s+" + str(threads) + r"\b", log),
            f"Requested OpenMP team {threads} was not used")
    rec = re.findall(r"^TIMESTEP_DIAG step=(\d+) t=\s*(\S+) cfl_dt=\s*(\S+) accepted_dt=\s*(\S+)",
                     log, re.M)
    require(bool(rec), "Missing timestep diagnostics")
    data = np.array([[float(v) for v in row] for row in rec])
    require(np.isfinite(data).all(), "Nonfinite timestep diagnostics")
    require(np.array_equal(data[:, 0], np.arange(1, len(data) + 1)), "Missing timestep records")
    require(np.all(data[:, 3] > 0) and np.all(data[:, 3] <= dx/16*(1+1e-12)),
            "Invalid accepted timestep")
    np.testing.assert_allclose(data[0, 1], start, rtol=0, atol=1e-8)
    np.testing.assert_allclose(data[1:, 1], data[:-1, 1]+data[:-1, 3], rtol=0, atol=1e-8)
    np.testing.assert_allclose(data[-1, 1]+data[-1, 3], END, rtol=0, atol=1e-8)
    return dict(steps=len(data), minimum_dt=float(data[:, 3].min()),
                maximum_dt=float(data[:, 3].max()))


def x95(thickness, dx):
    """Piecewise-constant inverse cumulative volume, per unit transverse width."""
    cumulative = np.cumsum(thickness) * dx
    target = 0.95 * cumulative[-1]
    require(target > 0, "Empty domain in percentile")
    cell = np.searchsorted(cumulative, target, side="left")
    prior = cumulative[cell-1] if cell else 0.
    require(thickness[cell] > 0, "Invalid percentile cell")
    return dx * cell + (target-prior) / thickness[cell]


def summarize(states, td, dx, label):
    mass = dx * (states[:, :, 0] + RHO*states[:, :, 4]).sum(axis=1)
    deposit_mass = dx * RHO * states[:, :, 4].sum(axis=1)
    energy = dx * (states[:, :, 3]+states[:, :, 5]).sum(axis=1)
    thickness = states[:, :, 0]/RHO + states[:, :, 4]
    x = np.array([x95(row, dx) for row in thickness])
    error = float(np.max(np.abs(mass-mass[0]))/mass[0])
    require(error <= 1e-8, f"{label}: closed mass budget {error:g}")
    require(np.all(np.diff(deposit_mass) >= 0), f"{label}: deposit mass decreased")
    require(np.all(states[:, [0, -1], [0, 0]] == 0)
            and np.all(states[:, [0, -1], 4] == 0), f"{label}: material reached boundary")
    require(np.max(np.diff(energy)) <= 1e-8*energy[0] and energy[-1] < energy[0],
            f"{label}: nonphysical combined heat evolution")
    advance = float(np.max(x)-x[0])
    require(advance >= 4., f"{label}: x95 advances only {advance:g} m")
    hd = states[:, :, 4]
    dry_cooling = ((states[-1, :, 0] == 0) & (hd[-1] > 0)
                   & (hd[-1] == hd[-2]) & (td[-1] < td[-2]))
    require(dry_cooling.any(), f"{label}: no independent exposed-deposit cooling")
    return dict(mass_relative_error=error, mass=mass.tolist(), deposit_mass=deposit_mass.tolist(),
                energy=energy.tolist(), x95=x.tolist(), x95_advance=advance,
                exposed_cooling_cells=int(dry_cooling.sum()))


def compare_same_grid(reference, observed, label):
    scale = np.max(np.abs(reference), axis=(0, 1))
    tolerance = np.maximum(ATOL, RTOL*scale)
    difference = np.max(np.abs(observed-reference), axis=(0, 1))
    require(np.all(difference <= tolerance), f"{label}: canonical discrepancy {difference}, limits {tolerance}")
    return difference.tolist()


def compare_grids(coarse, fine, dx, summary_c, summary_f):
    # Cell averages are integrated on the coarser of the two nested grids.
    tc = coarse[:, :, 0]/RHO + coarse[:, :, 4]
    tf = fine[:, :, 0]/RHO + fine[:, :, 4]
    tf = tf.reshape(len(TIMES), tc.shape[1], 2).mean(axis=2)
    volume = dx * tc[0].sum()
    l1 = float(np.max(dx*np.abs(tc-tf).sum(axis=1)/volume))
    front = float(np.max(np.abs(np.array(summary_c["x95"])-summary_f["x95"])))
    baseline = summary_c["energy"][0]-summary_c["mass"][0]*CP*TG
    energy = float(np.max(np.abs(np.array(summary_c["energy"])-summary_f["energy"]))/baseline)
    return dict(thickness_l1=l1, x95_max_difference_m=front, energy_relative_difference=energy)


def check_source_ledger(case, dx, states, resumed):
    """Verify closure from checkpoint inventories and integrated external heat terms."""
    start = 12 if resumed else 0
    with (case / "OUTPUT" / NAME / "diagnostics/conservation_budget.csv").open(newline="") as stream:
        reader = csv.DictReader(stream)
        require(len(reader.fieldnames) == len(set(reader.fieldnames)) == 54, "Invalid source ledger schema")
        rows = list(reader)
    require(len(rows) == len(TIMES[start:]), "Incomplete source ledger")

    def column(name):
        data = np.array([float(row[name]) for row in rows])
        require(np.isfinite(data).all(), f"Nonfinite ledger column {name}")
        return data

    np.testing.assert_allclose(column("time"), TIMES[start:], rtol=0, atol=1e-8)
    mass = dx*(states[:, :, 0]+RHO*states[:, :, 4]).sum(axis=1)
    heat = dx*(states[:, :, 3]+states[:, :, 5]).sum(axis=1)
    external = (column("injected_thermal_energy")+column("atmospheric_heat_input")
                +column("ground_mobile_heat_input")+column("deposit_ground_heat_input")
                +column("boundary_thermal_energy_in")-column("sea_thermal_energy_removed"))
    error = np.max(np.abs(heat[start:]-heat[0]-external))/heat[0]
    require(error <= 1e-8, f"Independent thermal closure: {error:g}")
    require(np.max(np.abs(column("system_mass_residual"))) <= 1e-8*mass[0], "System mass closure")
    require(np.max(np.abs(column("system_thermal_residual"))) <= 1e-8*heat[0], "System thermal closure")
    require(np.max(np.abs(column("source_thermal_residual"))) <= 1e-8*heat[0], "Source thermal closure")
    require(column("atmospheric_heat_input")[-1] < 0, "Missing atmospheric cooling")
    require(column("deposit_ground_heat_input")[-1] < 0, "Missing deposit ground cooling")
    return {"independent_thermal_residual": float(error)}


def run(solver, root):
    root.mkdir(parents=True, exist_ok=False)
    results, summaries, evidence = {}, {}, {}
    for label, dx, threads in MATRIX:
        case = root / label
        prepare(case, dx)
        inp = case / "IMEX_SfloW2D.inp"
        content = inp.read_text(encoding="ascii")
        require(content.count("&RUN_PARAMETERS") == 1, "Unexpected run namelist")
        inp.write_text(content.replace("&RUN_PARAMETERS", "&RUN_PARAMETERS\n CONSERVATION_BUDGET_DIAGNOSTIC_FLAG=T,"),
                       encoding="ascii")
        resumed = label == "restart"
        if resumed:
            source = root / "dx2/OUTPUT" / NAME / "restart/checkpoint_12.bin"
            shutil.copy2(source, case / "resume.bin")
            inp = case / "IMEX_SfloW2D.inp"
            text = inp.read_text(encoding="ascii")
            require(text.count("'initial_0000.q_2d'") == 1, "Unexpected restart namelist")
            inp.write_text(text.replace("'initial_0000.q_2d'", "'resume.bin'"), encoding="ascii")

        env = os.environ.copy()
        env.update(OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
                   OPENBLAS_NUM_THREADS="1", IMEX_TIMESTEP_DIAGNOSTICS="all",
                   IMEX_ARCHIVE_CHECKPOINTS="1")
        start = time.monotonic()
        with (case / "solver.log").open("w", encoding="utf-8") as log:
            process = subprocess.run([str(solver)], cwd=case, env=env, stdout=log,
                                     stderr=subprocess.STDOUT, timeout=600, check=False)
        elapsed = time.monotonic() - start
        log = (case / "solver.log").read_text(encoding="utf-8", errors="replace")
        require(process.returncode == 0, f"{label}: solver failed\n{log[-12000:]}")
        evidence[label] = dict(dx=dx, threads=threads, runtime_seconds=elapsed,
                               **check_timesteps(log, 120 if resumed else 0, dx, threads))
        states, td = read_run(case, dx, resumed)
        if resumed:
            evidence[label]["max_field_difference"] = compare_same_grid(results["dx2"][13:], states, label)
            # Include the common checkpoint and pre-restart history in the budget.
            states = np.concatenate((results["dx2"][:13], states))
            td = np.concatenate((summaries["dx2"]["td"][:13], td))
        else:
            expected_h = np.array(initial_depth(dx))
            np.testing.assert_allclose(states[0, :, 0]/RHO, expected_h, rtol=1e-10, atol=1e-12)
            require(np.all(states[0, :, 4:] == 0), f"{label}: initial deposit exists")
            np.testing.assert_allclose(states[0, :, 3], states[0, :, 0]*CP*T0, rtol=1e-10, atol=ATOL)
            require(np.all(states[0, :, 1:3] == 0), f"{label}: initial velocity not zero")
            if label.startswith("omp"):
                evidence[label]["max_field_difference"] = compare_same_grid(results["dx2"], states, label)
        evidence[label].update(check_source_ledger(case, dx, states, resumed))
        results[label] = states
        summary = summarize(states, td, dx, label)
        summaries[label] = dict(summary, td=td)
        evidence[label].update({k: v for k, v in summary.items() if not isinstance(v, list)})
        with (case / "summary.csv").open("w", newline="", encoding="ascii") as stream:
            writer = csv.writer(stream)
            writer.writerow(("time", "total_mass_per_width", "deposit_mass_per_width",
                             "sensible_energy_per_width", "x95"))
            writer.writerows(zip(TIMES, summary["mass"], summary["deposit_mass"],
                                 summary["energy"], summary["x95"]))
        (root / "summary.json").write_text(json.dumps(evidence, indent=2)+"\n")
        print(f"PASS: {label}: {evidence[label]}", flush=True)

    coarse = compare_grids(results["dx4"], results["dx2"], 4, summaries["dx4"], summaries["dx2"])
    fine = compare_grids(results["dx2"], results["dx1"], 2, summaries["dx2"], summaries["dx1"])
    evidence["grid_comparison"] = {"4_to_2": coarse, "2_to_1": fine}
    (root / "summary.json").write_text(json.dumps(evidence, indent=2)+"\n")
    require(fine["thickness_l1"] <= 0.05, f"Fine-pair inventory discrepancy: {fine}")
    require(fine["thickness_l1"] <= coarse["thickness_l1"]+0.001, "Grid refinement worsened inventory")
    require(fine["x95_max_difference_m"] <= 4, f"Fine-pair front discrepancy: {fine}")
    require(fine["energy_relative_difference"] <= 0.01, f"Fine-pair thermal discrepancy: {fine}")
    evidence["status"] = "PASS"
    (root / "summary.json").write_text(json.dumps(evidence, indent=2)+"\n")
    print(f"PASS: S1 fixed grid comparison {evidence['grid_comparison']}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    args = parser.parse_args()
    solver = args.solver.resolve(strict=True)
    run(solver, args.workdir.resolve())


if __name__ == "__main__":
    main()
