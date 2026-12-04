#!/usr/bin/env python3
"""Check that the current scientific verification plan names runnable suites."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PLAN = ROOT / "TESTS/ACCEPTANCE/acceptance_plan.json"


def main():
    plan = json.loads(PLAN.read_text(encoding="utf-8"))
    unit = plan["unit_tests"]
    solver = [item["name"] for item in plan["solver_tests"]]
    active = unit + solver
    errors = []
    for name in active:
        if not (ROOT / "TESTS" / name / "run_test.sh").is_file():
            errors.append(f"{name}: run_test.sh missing")
    if len(active) != len(set(active)):
        errors.append("duplicate active suite in verification plan")
    ids = set()
    for criterion in plan["criteria"]:
        key = criterion["id"]
        if key in ids:
            errors.append(f"{key}: duplicate scientific property")
        ids.add(key)
        missing = set(criterion["tests"]) - set(active)
        if missing:
            errors.append(f"{key}: references inactive suites: {sorted(missing)}")
        if criterion["coverage"] not in {"defined", "partial"}:
            errors.append(f"{key}: invalid coverage classification")
        if not criterion["requirement"] or not criterion["gap"]:
            errors.append(f"{key}: missing requirement or scope")
    for error in errors:
        print("FAIL:", error)
    if errors:
        return 1
    print(f"PASS: {len(unit)} unit, {len(solver)} solver suites; "
          f"{sum(c['coverage'] == 'partial' for c in plan['criteria'])} properties with partial coverage")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
