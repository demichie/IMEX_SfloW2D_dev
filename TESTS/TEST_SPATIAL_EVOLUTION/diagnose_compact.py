#!/usr/bin/env python3
"""Compare compiler-dependent compact-front trajectories without changing solver physics."""
import argparse
import itertools
import json
from pathlib import Path
import sys

import numpy as np

import check_cases as cases

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "TESTS/TEST_PCCU_GATE_H"))
from build_dt_observer import build

NAME = "dynamic_compact-slope-0-curvature-0"
COUNT, DURATION, DX = 10, 0.02, 0.75
PROFILES = ("O0", "O2", "O3", "Ofast")
FACE_FIELDS = ("eta_left", "eta_right", "h_left", "h_right", "a_minus", "a_plus",
               "gamma_left", "gamma_right") + tuple(
    f"{group}_{index}" for group in
    ("primitive_left", "primitive_right", "q_left", "q_right", "flux", "path", "left", "right")
    for index in range(1, 5))
EPS = np.finfo(np.float64).eps


def fixture():
    # Exactly the ordinary matrix fixture, including its dry collar and datum.
    vertices, _, q = cases.spatial.fixture("dynamic_compact")
    vertices = np.pad(vertices + max(0., 1 - vertices.min()), 12, mode="edge")
    initial = np.pad(q, ((12, 12), (12, 12), (0, 0)), mode="edge")
    initial[..., 3] = initial[..., 0]*cases.CP*cases.TEMP
    return initial, vertices


def run_case(solver, root, label, initial, vertices):
    q = cases.solver_run.run(solver, root, label, initial[None], DURATION, COUNT,
                             threads=1, allow_dry=True, adaptive=True,
                             model="none", method="EXPLICIT", group=1,
                             spacing=DX, vertices=vertices, flags=(False, False),
                             limiter=3, materials=cases.materials("liquid", False))[0]
    directory = root / label / f"{COUNT:04d}-threads-1"
    history = np.load(directory / "accepted_steps.npy")
    cases.admissible(q, None)
    return directory, history, q


def states(directory, history, initial, final):
    times = np.fromfile(directory / "accepted_times.bin", dtype=np.float64).reshape(-1, 2)
    if not np.array_equal(times, history[:, [1, 3]]):
        raise AssertionError("observed times differ from accepted time diagnostics")
    data = np.fromfile(directory / "accepted_states.bin", dtype=np.float64)
    data = data.reshape(len(history), *initial.shape[:2], 3)
    if not np.isfinite(data).all() or not np.array_equal(data[-1], final[..., :3]):
        raise AssertionError("invalid observed state or mismatch with final snapshot")
    return np.concatenate((initial[None, ..., :3], data), axis=0)


def faces(directory, times):
    # The observer is run with one OpenMP thread, so records cannot interleave.
    by_time = {float(t): i for i, t in enumerate(times)}
    keys, values = [], []
    seen = set()
    for line in (directory / "solver.log").read_text().splitlines():
        if not line.startswith("PCCU_FACE_TRACE"):
            continue
        fields = line.split()
        direction, j, k = map(int, fields[1:4])
        t = float(fields[4])
        if t not in by_time:
            raise AssertionError(f"unmatched face evaluation time {t}")
        key = (by_time[t], direction, j, k)
        row = np.array([float(v) for v in fields[5:]])
        if key in seen or len(row) != len(FACE_FIELDS) or not np.isfinite(row).all():
            raise AssertionError(f"invalid or duplicate face record {key}, shape {row.shape}")
        seen.add(key)
        keys.append(key)
        values.append(row)
    if not keys:
        raise AssertionError("no face observations")
    return np.array(keys, dtype=int), np.array(values)


def collect(solver, root, profile):
    initial, vertices = fixture()
    root.mkdir(parents=True)
    _, history, final = run_case(solver, root, "production", initial, vertices)
    # First reuse exactly the uninstrumented numerical objects. Then record
    # every face in a separate numerical object and independently check drift.
    build(solver, root / "state_observer", ROOT, include_states=True)
    d, h, q = run_case(root / "state_observer/observe_accepted_times", root,
                       "state-trace", initial, vertices)
    trajectory = states(d, h, initial, q)
    if not np.array_equal(h, history) or not np.array_equal(q, final):
        raise AssertionError("state-only observer changed the production run")
    build(solver, root / "face_observer", ROOT, include_states=True, include_faces=True)
    d, h, q = run_case(root / "face_observer/observe_accepted_times", root,
                       "face-trace", initial, vertices)
    traced = states(d, h, initial, q)
    identical = (np.array_equal(h, history) and np.array_equal(q, final)
                 and np.array_equal(traced, trajectory))
    keys, rows = faces(d, h[:, 1])
    np.savez_compressed(root / "trajectory.npz", states=trajectory, history=history,
                        initial=initial, vertices=vertices, face_keys=keys, face_values=rows,
                        face_history=h, face_states=traced)
    evidence = dict(profile=profile, accepted_steps=len(history),
                    state_observer_identical=True, face_observer_identical=bool(identical),
                    recorded_faces=len(keys), face_fields=FACE_FIELDS)
    (root / "profile.json").write_text(json.dumps(evidence, indent=2)+"\n")
    print(json.dumps(evidence), flush=True)


def state_difference(a, b, scale):
    if a.shape != b.shape:
        return {"comparable": False, "shapes": [list(a.shape), list(b.shape)]}
    records = []
    for step, (left, right) in enumerate(zip(a, b)):
        error = np.abs(left-right)/scale
        k, j, component = np.unravel_index(np.argmax(error), error.shape)
        records.append(dict(step=step, scaled_error=float(error[k, j, component]),
                            j=int(j+1), k=int(k+1), component=int(component+1),
                            left=float(left[k, j, component]), right=float(right[k, j, component])))
    return dict(comparable=True, steps=records,
                first_nonzero=next((r for r in records if r["scaled_error"] > 0), None),
                first_above_64eps=next((r for r in records if r["scaled_error"] > 64*EPS), None),
                maximum=max(records, key=lambda r: r["scaled_error"]))


def face_difference(a, b):
    # Match ordinal accepted step, direction and Fortran face indices.
    left = {tuple(key): value for key, value in zip(a["face_keys"], a["face_values"])}
    right = {tuple(key): value for key, value in zip(b["face_keys"], b["face_values"])}
    common = sorted(left.keys() & right.keys())
    if not common:
        raise AssertionError("no shared face observations")
    records = []
    for step, group in itertools.groupby(common, key=lambda key: key[0]):
        keys = list(group)
        l = np.stack([left[key] for key in keys])
        r = np.stack([right[key] for key in keys])
        # Normalize each field by its maximum magnitude on the current step;
        # this is a localization metric, not a scientific acceptance gate.
        scale = np.maximum(1., np.maximum(np.max(abs(l), axis=0), np.max(abs(r), axis=0)))
        error = abs(l-r)/scale
        i, field = np.unravel_index(np.argmax(error), error.shape)
        _, direction, j, k = keys[i]
        records.append(dict(step=int(step+1), direction=int(direction), j=int(j), k=int(k),
                            field=FACE_FIELDS[field], scaled_error=float(error[i, field]),
                            left=float(l[i, field]), right=float(r[i, field]),
                            left_trace=dict(zip(FACE_FIELDS, l[i].tolist())),
                            right_trace=dict(zip(FACE_FIELDS, r[i].tolist()))))
    return dict(unmatched_left=len(left.keys()-right.keys()),
                unmatched_right=len(right.keys()-left.keys()), steps=records,
                first_above_64eps=next((r for r in records if r["scaled_error"] > 64*EPS), None),
                maximum=max(records, key=lambda r: r["scaled_error"]))


def compare(root, output):
    data = {p: np.load(root / p / "trajectory.npz") for p in PROFILES}
    meta = {p: json.loads((root / p / "profile.json").read_text()) for p in PROFILES}
    result = {"profiles": meta, "comparisons": {}, "reference": {}}
    initial = data["O0"]["initial"]
    scale = cases.scales(initial)[:3]
    for p in PROFILES:
        d = data[p]
        if not np.array_equal(initial, d["initial"]) or not np.array_equal(
                data["O0"]["vertices"], d["vertices"]):
            raise AssertionError("compiler profiles used different fixtures")
        # Independent trajectory on this build's actual accepted time grid.
        params = cases.kt.Parameters(rho_a=cases.RHO_A, eps_sing=1.e-10,
                                     slope_correction=False, curvature_term=False)
        q = np.zeros_like(initial)
        q[..., :3] = initial[..., :3]
        reference = [q[..., :3].copy()]
        for dt in d["history"][:, 3]:
            q, _ = cases.kt.advance(q, d["vertices"], DX, DX, [dt], params)
            reference.append(q[..., :3].copy())
        result["reference"][p] = state_difference(d["states"], np.stack(reference), scale)
    for p, q in itertools.combinations(PROFILES, 2):
        a, b = data[p], data[q]
        same_times = np.array_equal(a["history"][:, [1, 3]], b["history"][:, [1, 3]])
        record = {"same_accepted_times": bool(same_times)}
        if same_times:
            record["states"] = state_difference(a["states"], b["states"], scale)
            if meta[p]["face_observer_identical"] and meta[q]["face_observer_identical"]:
                record["faces"] = face_difference(a, b)
            else:
                record["faces_unverified"] = "face instrumentation changed at least one trajectory"
        else:
            record["not_compared"] = "different accepted time grids"
        result["comparisons"][f"{p}-{q}"] = record
    output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    for key, row in result["comparisons"].items():
        print(key, json.dumps(row.get("states", {}).get("maximum", row.get("not_compared"))))
    for p, row in result["reference"].items():
        print("reference", p, json.dumps(row["maximum"]))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="command", required=True)
    collect_cli = sub.add_parser("collect")
    collect_cli.add_argument("--solver", required=True, type=Path)
    collect_cli.add_argument("--workdir", required=True, type=Path)
    collect_cli.add_argument("--profile", choices=PROFILES, required=True)
    compare_cli = sub.add_parser("compare")
    compare_cli.add_argument("--workdir", required=True, type=Path)
    compare_cli.add_argument("--output", required=True, type=Path)
    args = cli.parse_args()
    if args.command == "collect":
        collect(args.solver.resolve(), args.workdir.resolve(), args.profile)
    else:
        compare(args.workdir.resolve(), args.output.resolve())
