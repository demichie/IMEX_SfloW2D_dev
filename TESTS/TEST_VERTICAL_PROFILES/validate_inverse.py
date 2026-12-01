#!/usr/bin/env python3
"""Round-trip the actual Fortran conservative map on the adaptive off-grid states.

This is an inverse-consistency study, not another independent quadrature
accuracy test. All results, including failed seeds and nonconvergence, are
written before the study gate is assessed.
"""
import argparse
from collections import Counter, defaultdict
import csv
from pathlib import Path
import subprocess

import numpy as np

from validate_offgrid import N_SAMPLE, STUDIES, Table, check

SEEDS = {0: "uniform", 1: "reference_control", 2: "perturbed_low", 3: "perturbed_high"}
KINDS = {0: "physical", 1: "negative_mass", 2: "negative_momentum",
         3: "zero_energy", 4: "inconsistent_inventory", 5: "above_h_max"}
BAD_ACCEPTANCE = {"invalid_accepted", "full_map_rejected", "bad_residual", "different_root"}


def sample_values(row):
    """Reuse the exact sampled composition and material data, without recomputing them."""
    w = np.array([float(row[k]) for k in ("h", "speed", "temperature_mean")])
    x = np.array([float(row[f"x{i}"]) for i in range(1, 4)])
    rho = np.array([float(row[f"rho{i}"]) for i in range(1, 4)])
    cp = np.array([float(row[f"cp{i}"]) for i in range(1, 4)])
    return w, x, rho, cp


def extra_states(family, table, base):
    """Add transition, thickness-bound and zero-speed cases with admissible composition."""
    w, x, rho, cp = base
    h_min = float(table.attrs["h_min"])
    h_max = float(table.attrs["h_max"])
    h_transition = h_min*float(table.attrs["transition_ratio"])
    u, t = w[1:]

    def state(h, speed):
        composition = x.copy()
        if family == "keim" and h > h_min:
            coords = {"thickness": h, "speed": speed, "temperature": t}
            weights = np.array([0.4, 0.6])
            bounds = table.basal_bounds(coords, 2)
            alpha_s = 0.5*float(table.attrs["max_solid_volume_fraction"])*weights/(weights@bounds)
            alpha = np.r_[alpha_s, 1-alpha_s.sum()]
            composition = alpha*rho
            composition /= composition.sum()
        return np.array([h, speed, t]), composition, rho, cp

    thicknesses = (0.5*h_min, h_min*(1-1e-6), h_min, h_min*(1+1e-6),
                   h_transition*(1-1e-6), h_transition,
                   min(h_max, h_transition*(1+1e-6)),
                   np.nextafter(h_max, 0.), h_max)
    extra = [(f"thickness_{i}", 0, state(h, u)) for i, h in enumerate(thicknesses)]
    for speed, label in ((0., "zero_speed"), (1e-12, "near_zero_speed")):
        extra.append((f"thin_{label}", 0, state(0.5*h_min, speed)))
        if family != "keim":
            extra.append((f"wet_{label}", 0, state(h_transition, speed)))
    for kind in range(1, 5):
        extra.append((KINDS[kind], kind, state(0.5*h_min, u)))
    if family == "biagioli":
        extra.append((KINDS[5], 5, state(h_max, u)))
    return extra


def write_csv(path, rows):
    if rows:
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["study"], row["seed_name"], row["aitken"])].append(row)
    result = []
    for (study, seed, aitken), group in groups.items():
        counts = Counter(row["status"] for row in group)
        converged = [row for row in group if row["status"] == "converged"]
        evaluations = [int(row["evaluations"]) for row in converged]
        sweeps = [int(row["sweeps"]) for row in converged]
        result.append(dict(
            study=study, seed=seed, aitken=aitken, attempts=len(group),
            converged=counts["converged"], seed_rejected=counts["seed_rejected"],
            not_converged=counts["not_converged"], reference_rejected=counts["reference_rejected"],
            invalid_rejected=counts["invalid_rejected"], invalid_accepted=counts["invalid_accepted"],
            full_map_rejected=counts["full_map_rejected"], bad_residual=counts["bad_residual"],
            different_root=counts["different_root"],
            total_evaluations=sum(int(row["evaluations"]) for row in group),
            seed_retries=sum(int(row["seed_retries"]) for row in group),
            recovered_seeds=sum(int(row["seed_retries"]) > 0 for row in converged),
            mean_success_evaluations=float(np.mean(evaluations)) if evaluations else "",
            p95_success_evaluations=float(np.quantile(evaluations, 0.95)) if evaluations else "",
            max_success_sweeps=max(sweeps, default=""),
            accepted_aitken=sum(int(row["accelerated"]) for row in group),
            rejected_aitken=sum(int(row["rejected"]) for row in group),
            max_roundtrip_error=max((float(row["roundtrip_error"]) for row in converged), default=""),
            max_primitive_error=max((float(row["primitive_error"]) for row in converged), default=""),
        ))
    return result


def compare_work(rows):
    """Compare evaluation work on paired successful runs, not different populations."""
    pairs = defaultdict(dict)
    for row in rows:
        if row["status"] == "converged":
            pairs[(row["study"], row["sample"], row["seed_name"])][row["aitken"]] = row
    groups = defaultdict(list)
    for (study, _, seed), pair in pairs.items():
        if set(pair) == {"0", "1"}:
            groups[(study, seed)].append((int(pair["0"]["evaluations"]), int(pair["1"]["evaluations"])))
    return [dict(study=study, seed=seed, paired_successes=len(values),
                 plain_evaluations=sum(a for a, _ in values),
                 aitken_evaluations=sum(b for _, b in values),
                 fewer=sum(b<a for a, b in values), equal=sum(b==a for a, b in values),
                 more=sum(b>a for a, b in values))
            for (study, seed), values in groups.items()]


def run(runtime, output):
    with (output/"samples.csv").open(newline="") as stream:
        samples = [row for row in csv.DictReader(stream) if row["adaptive"] == "True"]
    all_rows = []
    for study, (family, _, _) in STUDIES.items():
        selected = [row for row in samples if row["study"] == study]
        check(len(selected) == N_SAMPLE, f"{study}: incomplete adaptive samples")
        levels = {int(row["level"]) for row in selected}
        check(len(levels) == 1, f"{study}: ambiguous adaptive table")
        table_path = output/f"{study}_{levels.pop()}.nc"
        table = Table(table_path)
        check(bool(table.attrs["adaptive_sampling"]), f"{study}: expected adaptive table")
        states = [(f"offgrid_{row['sample']}", 0, sample_values(row)) for row in selected]
        base = next(state for _, _, state in states[15:] if 0 < state[1][:-1].sum() < 1)
        states.extend(extra_states(family, table, base))
        input_file = output/f"{study}_inverse_input.txt"
        output_file = output/f"{study}_inverse.csv"
        with input_file.open("w") as stream:
            for i, (_, kind, state) in enumerate(states):
                values = np.concatenate(state)
                stream.write(f"{i} {kind} " + " ".join(format(v, ".17g") for v in values) + "\n")
        result = subprocess.run([str(runtime), "inverse_study", str(table_path), family,
                                 str(input_file), str(output_file)], check=False)
        if output_file.exists():
            with output_file.open(newline="") as stream:
                raw = list(csv.DictReader(stream))
            for row in raw:
                i = int(row["sample"])
                row["study"] = study
                row["family"] = family
                row["case"] = states[i][0]
                row["seed_name"] = SEEDS.get(int(row["seed"]), "reference_rejected")
                row["target_kind"] = KINDS[int(row["kind"])]
            all_rows.extend(raw)
            write_csv(output/"inverse_samples.csv", all_rows)
            write_csv(output/"inverse_summary.csv", summarize(all_rows))
            write_csv(output/"inverse_work.csv", compare_work(all_rows))
        else:
            raw = []
        check(result.returncode == 0, f"{study}: Fortran inverse study execution failed")
        actual = defaultdict(list)
        for row in raw:
            actual[int(row["sample"])].append(row)
        for i, (_, kind, _) in enumerate(states):
            rows = actual[i]
            expected = {(-1, -1)} if any(r["status"] == "reference_rejected" for r in rows) else {
                (seed, method) for seed in range(1 if kind else 4) for method in range(2)}
            observed = {(int(r["seed"]), int(r["aitken"])) for r in rows}
            check(observed == expected and len(rows) == len(expected), f"{study}: incomplete sample {i}")
        print(f"{study}: inverse coverage {dict(Counter(row['status'] for row in raw))}", flush=True)

    # Reference rejection, any incorrect accepted answer, or failure of either
    # standard uniform-seeded inversion is a coverage failure. Perturbed-seed
    # failures remain explicit diagnostics of the local basin of convergence.
    failures = [r for r in all_rows if r["status"] in BAD_ACCEPTANCE
                or r["status"] == "reference_rejected"
                or (r["kind"] == "0" and r["seed"] in ("0", "1")
                    and r["status"] != "converged")
                or (r["kind"] != "0" and r["status"] != "invalid_rejected")]
    print(f"Inverse coverage: {len(all_rows)} attempts; {len(failures)} mandatory failures", flush=True)
    for row in failures[:12]:
        print("Inverse failure:", row["study"], row["case"], row["seed_name"],
              row["aitken"], row["status"], row["residual"], flush=True)
    check(not failures, "mandatory inverse coverage failed; see inverse_samples.csv")
    check(any(r["status"] == "converged" and r["seed"] == "0" and int(r["seed_retries"]) > 0
              for r in all_rows), "uniform-seed recovery path was not exercised")
    print("PASS: sampled inverse coverage and invalid target rejection", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runtime", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.runtime.resolve(), args.output.resolve())
