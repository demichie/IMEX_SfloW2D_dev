#!/usr/bin/env python3
"""Compare pinned solver revisions and individual diagnostic costs."""
import argparse
import csv
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import shutil
import statistics
import subprocess
import sys
import time
import zipfile

import numpy as np


OLD = "131200c28be7ccbda873780757d4317b52acdc61"
CURRENT = "4eb868916ca12445ee68a8ea63f40cbc8a2ef07e"
MODES = {
    "old_off": ("old", False, False),
    "current_off": ("current", False, False),
    "current_packing": ("current", True, False),
    "current_budget": ("current", False, True),
}
STEPS = re.compile(
    r"TIMESTEP_DIAG step=\s*(\d+)\s+t=\s*(\S+)\s+cfl_dt=\s*(\S+)"
    r"\s+accepted_dt=\s*(\S+)\s+max_a_x=\s*(\S+)\s+max_a_y=\s*(\S+)"
)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(path):
    checksum = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def command_output(args, cwd=None):
    return subprocess.check_output(args, cwd=cwd, text=True).strip()


def solver_metadata(path, revision):
    require(path.is_file() and os.access(path, os.X_OK), f"Missing executable: {path}")
    root = path.parent.parent
    require(path == root / "src/IMEX_SfloW2D", f"Use the solver in its original build tree: {path}")
    if (root / ".git").exists():
        head = command_output(["git", "rev-parse", "HEAD"], root)
        require(head == revision, f"{root}: expected {revision}, found {head}")
        require(not command_output(["git", "status", "--porcelain", "--untracked-files=no", "--",
                                    "src", "configure.ac", "Makefile.am"], root),
                f"Tracked build/source changes in {root}")
        provenance = "git_head_and_tracked_status"
    else:
        # A GitHub commit ZIP has no Git metadata. Preserve its extracted
        # directory name; this identifies the requested archive but does
        # not attest that its sources have remained unmodified.
        expected_name = f"IMEX_SfloW2D_dev-{revision}"
        require(root.name == expected_name,
                f"Use the unrenamed commit ZIP directory {expected_name}, found {root}")
        provenance = "commit_zip_directory_name_only"
    config = root / "config.status"
    require(config.is_file(), f"Missing configuration record in {root}")
    return {"path": str(path), "sha": revision, "provenance": provenance,
            "binary_sha256": digest(path),
            "configure": command_output([str(config), "--config"], root)}


def set_parameter(text, key, value):
    expression = rf"(?im)^[ \t]*{re.escape(key)}[ \t]*=.*$"
    text, count = re.subn(expression, f" {key}={value},", text)
    if count == 0 and key == "CONSERVATION_BUDGET_DIAGNOSTIC_FLAG":
        text, count = re.subn(r"(?im)^&RUN_PARAMETERS[ \t]*$",
                              f"&RUN_PARAMETERS\n {key}={value},", text)
    require(count == 1, f"Expected exactly one setting for {key}")
    return text


def prepare_fixtures(repo, evidence, args):
    helper = repo / "TESTS/TEST_LIE_OPENMP_END_TO_END/compare_threads.py"
    spec = importlib.util.spec_from_file_location("lie_fixture", helper)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    single = module.prepare(repo, evidence, "EXAMPLE_2D", cells=args.single_cells,
                            horizon=f"{args.single_horizon:.16g}")
    text = (single / "IMEX_SfloW2D.inp").read_text()
    (single / "IMEX_SfloW2D.inp").write_text(set_parameter(text, "CFL", "0.06"))
    example = repo / "EXAMPLES/EXAMPLE_ETNA_TWO_LAYER"
    etna = evidence / "fixtures/EXAMPLE_ETNA_TWO_LAYER"
    (etna / "DEM").mkdir(parents=True)
    shutil.copyfile(example / "IMEX_SfloW2D.inp", etna / "IMEX_SfloW2D.inp")
    original = etna / "DEM/Etna2014_crop.asc"
    dem_zip = repo / "EXAMPLES/EXAMPLE_ETNA/DEM/Etna2014_crop.zip"
    with zipfile.ZipFile(dem_zip) as archive:
        members = [name for name in archive.namelist() if Path(name).name == original.name]
        require(len(members) == 1, "Original Etna DEM member not unique")
        with archive.open(members[0]) as source, original.open("wb") as target:
            shutil.copyfileobj(source, target)
    subprocess.run([sys.executable, str(example / "prepare.py"), "--directory", str(etna)],
                   check=True)
    # The generated input reads only the processed topography and thickness.
    original.unlink()
    fixtures = {"single": (single, args.single_horizon, "example2D", 1),
                "etna": (etna, args.etna_horizon, "exampleEtna_two_layer", 2)}
    for directory, horizon, _, _ in fixtures.values():
        path = directory / "IMEX_SfloW2D.inp"
        text = path.read_text()
        for key, value in (("T_END", f"{horizon:.16g}"),
                           ("DT_OUTPUT", f"{horizon/2:.16g}"),
                           ("OUTPUT_CONS_FLAG", "T"),
                           ("OUTPUT_ESRI_FLAG", "F"),
                           ("OUTPUT_NETCDF_FLAG", "F"),
                           ("OUTPUT_RUNOUT_FLAG", "F"),
                           ("CONSERVATION_BUDGET_DIAGNOSTIC_FLAG", "F")):
            text = set_parameter(text, key, value)
        path.write_text(text)
    return fixtures


def observe(target, log, horizon, run_name, layers, threads, packing, budget):
    match = re.search(r"Parallel run:\s*number of threads used\s+(\d+)", log)
    require(match and int(match.group(1)) == threads, "Actual team size mismatch")
    require(("PACKING_DIAGNOSTICS precision=" in log) == packing, "Packing observer mismatch")
    rows = [[float(x) for x in m.groups()] for m in STEPS.finditer(log)]
    require(rows and all(math.isfinite(x) for row in rows for x in row), "Missing/nonfinite steps")
    for i, row in enumerate(rows):
        require(row[0] == i+1 and row[3] > 0, "Invalid step history")
        if i:
            require(math.isclose(row[1], rows[i-1][1]+rows[i-1][3], rel_tol=0, abs_tol=1e-10),
                    "Noncontiguous accepted time history")
    require(math.isclose(rows[-1][1]+rows[-1][3], horizon, rel_tol=0, abs_tol=1e-10),
            "Solver did not reach prescribed horizon")
    root = target / "OUTPUT" / run_name
    snapshots = root / "snapshots"
    hashes = {}
    for path in sorted(snapshots.rglob("*.q_2d")):
        hashes[str(path.relative_to(snapshots))] = digest(path)
    require(hashes, "Missing conservative outputs")
    upper_mass = None
    for layer in range(1, layers+1):
        slot = "" if layers == 1 else f"_L{layer}"
        for index in range(3):
            paths = list(snapshots.rglob(f"{run_name}{slot}_{index:04d}.q_2d"))
            require(len(paths) == 1, "Missing or duplicate scheduled conservative output")
            data = np.loadtxt(paths[0], ndmin=2)
            require(data.shape[1] >= 7 and len(data) and np.all(np.isfinite(data)),
                    "Invalid conservative output")
            if layers == 2 and layer == 2 and index == 2:
                upper_mass = float(data[:, 2].sum()) * 100.0  # Canonical Etna 10 m cells.
    if layers == 2:
        require(upper_mass > 0, "Etna upper layer did not form; exchange benchmark is inactive")
    ledger = root / "diagnostics/conservation_budget.csv"
    require(ledger.is_file() == budget, "Conservation budget flag mismatch")
    transfer = None
    if budget:
        with ledger.open(newline="") as stream:
            records = list(csv.DictReader(stream))
        require(len(records) == 3, "Incomplete conservation ledger")
        if layers == 2:
            transfer = float(records[-1]["interlayer_mass_change_l2"])
            require(math.isfinite(transfer) and transfer > 0, "No net upward paired transfer")
    accepted = [(row[1], row[3]) for row in rows]
    return {"steps": len(rows),
            "accepted_sha256": hashlib.sha256(repr(accepted).encode()).hexdigest(),
            "snapshot_sha256": hashes, "upper_mass_kg": upper_mass,
            "net_upward_transfer_kg": transfer}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--old", required=True, type=Path)
    parser.add_argument("--current", required=True, type=Path)
    parser.add_argument("--old-revision", default=OLD, help="Expected full old commit SHA")
    parser.add_argument("--current-revision", default=CURRENT, help="Expected full current commit SHA")
    parser.add_argument("--evidence", required=True, type=Path)
    parser.add_argument("--threads", nargs="+", type=int, default=[4])
    parser.add_argument("--repetitions", type=int, default=5)
    parser.add_argument("--single-cells", type=int, default=192)
    parser.add_argument("--single-horizon", type=float, default=0.1)
    parser.add_argument("--etna-horizon", type=float, default=2.0)
    parser.add_argument("--timeout", type=int, default=1800)
    args = parser.parse_args()
    require(all(re.fullmatch(r"[0-9a-f]{40}", rev) for rev in
                (args.old_revision, args.current_revision)),
            "Expected full lowercase 40-character commit SHAs")
    require(args.repetitions >= 5 and args.single_cells >= 32 and
            args.single_horizon > 0 and args.etna_horizon >= 2.0 and
            all(n > 0 for n in args.threads) and len(set(args.threads)) == len(args.threads),
            "Require five repetitions, positive unique teams, cells >=32 and Etna horizon >=2 s")
    repo = Path(__file__).resolve().parents[2]
    evidence = args.evidence.resolve()
    evidence.mkdir(parents=True, exist_ok=False)
    solvers = {"old": args.old.resolve(), "current": args.current.resolve()}
    metadata = {key: solver_metadata(solvers[key], rev)
                for key, rev in (("old", args.old_revision), ("current", args.current_revision))}
    require(metadata["old"]["configure"] == metadata["current"]["configure"],
            "Configure options differ between the two build trees")
    report = {"solvers": metadata, "host": platform.platform(),
              "cpu": platform.processor(), "cpu_count": os.cpu_count(),
              "threads": args.threads, "repetitions": args.repetitions,
              "metric": "wall time including startup, fixed outputs and common timestep diagnostics",
              "single_cells": args.single_cells, "single_horizon": args.single_horizon,
              "etna_horizon": args.etna_horizon, "samples": [], "summary": []}
    report_file = evidence / "report.json"
    logs = evidence / "logs"
    logs.mkdir()
    try:
        fixtures = prepare_fixtures(repo, evidence, args)
        env0 = {k: v for k, v in os.environ.items() if not k.startswith("IMEX_")}
        env0.update(OMP_DYNAMIC="FALSE", OMP_PROC_BIND="CLOSE", OMP_PLACES="cores",
                    OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1",
                    IMEX_TIMESTEP_DIAGNOSTICS="all")
        report["environment"] = {k: env0[k] for k in ("OMP_DYNAMIC", "OMP_PROC_BIND",
            "OMP_PLACES", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
            "IMEX_TIMESTEP_DIAGNOSTICS")}
        for case, (fixture, horizon, run_name, layers) in fixtures.items():
            for threads in args.threads:
                schedule = [(mode, 0) for mode in MODES]
                rng = random.Random(20261205)
                for repeat in range(1, args.repetitions+1):
                    block = [(mode, repeat) for mode in MODES]
                    rng.shuffle(block)
                    schedule.extend(block)
                reference = {}
                for mode, repeat in schedule:
                    solver, packing, budget = MODES[mode]
                    name = f"{case}-t{threads}-{mode}-r{repeat}"
                    target = evidence / "work" / name
                    shutil.copytree(fixture, target)
                    path = target / "IMEX_SfloW2D.inp"
                    path.write_text(set_parameter(path.read_text(),
                        "CONSERVATION_BUDGET_DIAGNOSTIC_FLAG", "T" if budget else "F"))
                    shutil.copyfile(path, logs / f"{name}.inp")
                    env = dict(env0, OMP_NUM_THREADS=str(threads),
                               IMEX_PACKING_DIAGNOSTICS="1" if packing else "0")
                    log_path = logs / f"{name}.log"
                    with log_path.open("w") as stream:
                        start = time.perf_counter()
                        result = subprocess.run([str(solvers[solver])], cwd=target, env=env,
                            stdout=stream, stderr=subprocess.STDOUT, timeout=args.timeout)
                        elapsed = time.perf_counter()-start
                    require(result.returncode == 0, f"Solver failed: {log_path}")
                    observed = observe(target, log_path.read_text(), horizon, run_name,
                                       layers, threads, packing, budget)
                    signature = (observed["accepted_sha256"], observed["snapshot_sha256"])
                    if solver in reference:
                        require(signature == reference[solver],
                                f"Same-revision state or timestep changed: {name}")
                    else:
                        reference[solver] = signature
                    if budget:
                        shutil.copyfile(target / "OUTPUT" / run_name / "diagnostics/conservation_budget.csv",
                                        logs / f"{name}.csv")
                    report["samples"].append({"case": case, "threads": threads, "mode": mode,
                        "repeat": repeat, "seconds": elapsed, **observed})
                    report_file.write_text(json.dumps(report, indent=2)+"\n")
                    if repeat == 0 and not packing and not budget:
                        # Keep a cross-revision field comparison witness outside timed work.
                        snapshots = target / "OUTPUT" / run_name / "snapshots"
                        shutil.copytree(snapshots, evidence / "reference_snapshots" / case /
                                        f"t{threads}" / solver)
                    shutil.rmtree(target)
                    print(f"{name}: {elapsed:.3f}s, {observed['steps']} steps", flush=True)
                for mode in MODES:
                    selected = [s for s in report["samples"] if s["case"] == case and
                                s["threads"] == threads and s["mode"] == mode and s["repeat"] > 0]
                    times = [s["seconds"] for s in selected]
                    report["summary"].append({"case": case, "threads": threads, "mode": mode,
                        "median_seconds": statistics.median(times), "min_seconds": min(times),
                        "max_seconds": max(times), "steps": selected[0]["steps"]})
        for row in report["summary"]:
            group = [r for r in report["summary"] if r["case"] == row["case"] and
                     r["threads"] == row["threads"]]
            ref_mode = "old_off" if row["mode"] == "current_off" else "current_off"
            ref = next(r for r in group if r["mode"] == ref_mode)
            row["relative_to"] = ref_mode
            row["time_ratio"] = row["median_seconds"]/ref["median_seconds"]
        with (evidence / "summary.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(report["summary"][0]))
            writer.writeheader()
            writer.writerows(report["summary"])
    except Exception as error:
        report["error"] = str(error)
        raise
    finally:
        report_file.write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
