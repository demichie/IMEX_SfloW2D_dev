#!/usr/bin/env python3
"""Measure the standalone REAL runtime on a successful scientific CI dataset.

Only the benchmark executable's timed regions enter the performance metrics.
Replicated particle classes preserve the original integrated composition and
physical properties; the Keim tables for larger catalogs are generated
offline with the real generator, not modified by the benchmark.
"""
import argparse
from collections import defaultdict
import csv
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess

FAMILIES = {"uniform": "biagioli", "biagioli": "biagioli",
            "cerminara": "cerminara", "keim": "keim_full_range"}
OPERATIONS = {"conservative", "inverse_plain", "inverse_aitken",
              "conservative_flux", "boundary"}


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def write_csv(path, rows):
    if rows:
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


def read_states(path):
    states = []
    for line in path.read_text().splitlines():
        fields = line.split()
        check(len(fields) == 14, f"invalid benchmark source row: {path}")
        if int(fields[1]) == 0:
            states.append((int(fields[0]), [float(v) for v in fields[2:]]))
    check(states, f"no physical samples in {path}")
    return states


def split_state(state, classes):
    w, x, rho, cp = (state[:3], state[3:6], state[6:9], state[9:12])
    copies = classes//2
    return (w + [v/copies for v in x[:2]]*copies + x[2:]
            + rho[:2]*copies + rho[2:] + cp[:2]*copies + cp[2:])


def keim_table(generator, source, output, classes):
    if classes == 2:
        return source
    fixture = source.with_suffix(".nml").read_text()
    fixture, count = re.subn(r"\bn_solid\s*=\s*\d+", f"n_solid={classes}", fixture)
    check(count == 1, "missing Keim particle count")
    for name in ("rho_s", "diam_s", "sp_heat_s"):
        pattern = rf"(?m)^(\s*{name}\s*=\s*)([^\n]+)$"
        def expand(match):
            values = [v.strip() for v in match.group(2).split(",")]
            check(len(values) == 2, f"unexpected source catalog: {name}")
            return match.group(1) + ",".join(values*(classes//2))
        fixture, count = re.subn(pattern, expand, fixture)
        check(count == 1, f"missing Keim catalog field {name}")
    path = output/f"keim_{classes}.nc"
    path.with_suffix(".nml").write_text(fixture)
    with path.with_suffix(".generation.log").open("w") as log:
        subprocess.run([str(generator), str(path.with_suffix(".nml")), str(path)],
                       stdout=log, stderr=subprocess.STDOUT, check=True)
    return path


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[(row["family"], int(row["classes"]), row["operation"], int(row["threads"]))].append(row)
    summary = []
    for (family, classes, operation, threads), group in groups.items():
        times = [float(r["seconds"]) for r in group]
        calls = int(group[0]["calls"])
        evaluations = int(group[0]["evaluations"])
        check(all(int(r["evaluations"]) == evaluations for r in group), "inconsistent repeated work")
        median = statistics.median(times)
        summary.append(dict(family=family, classes=classes, operation=operation,
                            threads=threads, samples=group[0]["samples"], calls=calls,
                            repetitions=len(group), median_seconds=median, min_seconds=min(times),
                            max_seconds=max(times), ns_per_call=1e9*median/calls,
                            calls_per_second=calls/median,
                            mean_map_evaluations=evaluations/calls))
    baseline = {(r["family"], r["classes"], r["operation"]): r["median_seconds"]
                for r in summary if r["threads"] == 1}
    work = {}
    for row in summary:
        key = (row["family"], row["classes"], row["operation"])
        row["speedup"] = baseline[key]/row["median_seconds"]
        row["parallel_efficiency"] = row["speedup"]/row["threads"]
        if key in work:
            check(row["mean_map_evaluations"] == work[key], f"thread-dependent work: {key}")
        work[key] = row["mean_map_evaluations"]
    return summary


def run(runtime, generator, evidence, output, calls, repeats, threads, class_counts):
    output.mkdir(parents=True, exist_ok=True)
    check(calls > 0 and repeats > 0, "positive calls and repetitions required")
    check(threads and threads[0] == 1 and len(set(threads)) == len(threads)
          and all(t > 0 for t in threads), "thread list must start with 1 and contain distinct positive counts")
    check(class_counts and all(n >= 2 and n % 2 == 0 for n in class_counts)
          and len(set(class_counts)) == len(class_counts), "class counts must be distinct positive even counts")
    offgrid = evidence/"offgrid"
    with (offgrid/"inverse_samples.csv").open(newline="") as stream:
        accepted = {(r["study"], int(r["sample"]), r["aitken"])
                    for r in csv.DictReader(stream)
                    if r["kind"] == "0" and r["seed"] == "0" and r["status"] == "converged"}
    with (offgrid/"samples.csv").open(newline="") as stream:
        adaptive_levels = {r["study"]: int(r["level"]) for r in csv.DictReader(stream)
                           if r["adaptive"] == "True"}
    env = os.environ.copy()
    env["OMP_DYNAMIC"] = "FALSE"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env.setdefault("OMP_PROC_BIND", "close")
    env.setdefault("OMP_PLACES", "cores")
    metadata = dict(evidence=str(evidence), requested_calls=calls, repeats=repeats,
                    threads=threads, class_counts=class_counts,
                    omp_proc_bind=env["OMP_PROC_BIND"], omp_places=env["OMP_PLACES"],
                    logical_cpus=os.cpu_count(),
                    available_cpus=len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None)
    (output/"benchmark_config.json").write_text(json.dumps(metadata, indent=2)+"\n")
    all_rows = []
    for family, study in FAMILIES.items():
        states = read_states(offgrid/f"{study}_inverse_input.txt")
        for sample, _ in states:
            check(all((study, sample, method) in accepted for method in ("0", "1")),
                  f"source sample not validated: {study}/{sample}")
        source = (evidence/"uniform.nc" if family == "uniform" else
                  offgrid/f"{study}_{adaptive_levels[study]}.nc")
        check(source.is_file(), f"missing table {source}")
        # Complete cycles give every validated physical sample the same weight.
        n_calls = max(1, calls//len(states))*len(states)
        for classes in class_counts:
            table = keim_table(generator, source, output, classes) if family == "keim" else source
            stem = output/f"{family}_{classes}"
            input_path = stem.with_suffix(".txt")
            with input_path.open("w") as stream:
                stream.write(f"{classes} {len(states)} {n_calls} {repeats}\n")
                for _, state in states:
                    stream.write(" ".join(format(v, ".17g") for v in split_state(state, classes))+"\n")
            for thread_count in threads:
                env["OMP_NUM_THREADS"] = str(thread_count)
                report = output/f"{family}_{classes}_t{thread_count}.csv"
                log = report.with_suffix(".log")
                print(f"Benchmark {family}, {classes} classes, {thread_count} threads", flush=True)
                with log.open("w") as stream:
                    subprocess.run([str(runtime), "benchmark", str(table), family,
                                    str(input_path), str(report)], env=env, stdout=stream,
                                   stderr=subprocess.STDOUT, check=True)
                with report.open(newline="") as stream:
                    rows = list(csv.DictReader(stream))
                expected = {(op, r) for op in OPERATIONS for r in range(1, repeats+1)}
                check(len(rows) == len(expected)
                      and {(r["operation"], int(r["repeat"])) for r in rows} == expected,
                      f"incomplete benchmark report {report}")
                for row in rows:
                    check(int(row["threads"]) == thread_count and int(row["calls"]) == n_calls
                          and int(row["classes"]) == classes and int(row["samples"]) == len(states),
                          f"incorrect benchmark dimensions {report}")
                    check(math.isfinite(float(row["seconds"])) and float(row["seconds"]) > 0
                          and math.isfinite(float(row["checksum"])), f"invalid timing/checksum {report}")
                    row["family"] = family
                    row["study"] = study
                    row["table_bytes"] = table.stat().st_size
                all_rows.extend(rows)
                write_csv(output/"benchmark_samples.csv", all_rows)
                write_csv(output/"benchmark_summary.csv", summarize(all_rows))
    print("PASS: standalone REAL benchmark and per-sample OpenMP reproducibility")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runtime", type=Path)
    parser.add_argument("generator", type=Path)
    parser.add_argument("evidence", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--calls", type=int, default=1000000)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 2, 4, 8])
    parser.add_argument("--classes", type=int, nargs="+", default=[2, 4, 8])
    args = parser.parse_args()
    run(args.runtime.resolve(), args.generator.resolve(), args.evidence.resolve(), args.output.resolve(),
        args.calls, args.repeats, args.threads, args.classes)
