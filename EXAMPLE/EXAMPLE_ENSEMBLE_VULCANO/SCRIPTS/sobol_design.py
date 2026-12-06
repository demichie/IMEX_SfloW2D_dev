"""Shared Saltelli design and completeness checks for Vulcano."""
import numpy as np

N_BASE_SAMPLES = 64
OUTPUT_COLUMNS = ("final_runout", "final_area")


def sobol_problem(parameters):
    names = [p["name"] for p in parameters if p["type"] == "continuous"]
    groups = names.copy()
    for parameter in parameters:
        if parameter["type"] == "discrete_group":
            group = parameter["name"]
            for index in range(len(parameter["values"])):
                names.append(f"{group}_dummy_{index}")
                groups.append(group)
    return {
        "num_vars": len(names), "names": names, "groups": groups,
        "bounds": [[0, 1] for _ in names],
    }


def expected_sample_count(parameters):
    group_count = len(set(sobol_problem(parameters)["groups"]))
    return N_BASE_SAMPLES * (2 * group_count + 2)


def completed_sample_ids(runs_dir):
    return {
        int(path.parent.name.split(".")[1])
        for path in runs_dir.glob("ensemble.*/_SUCCESS")
        if path.parent.name.split(".")[1].isdigit()
    }


def complete_sobol_results(samples, results, parameters, completed_ids):
    """Return responses in the original sample-ID order, or a skip reason."""
    expected = expected_sample_count(parameters)
    if not results.columns.is_unique or not {"sample_id", *OUTPUT_COLUMNS}.issubset(results.columns):
        return None, "Missing sample IDs or required scalar outputs."
    if "sample_id" not in samples or samples["sample_id"].duplicated().any() or results["sample_id"].duplicated().any():
        return None, "Sample IDs must be present and unique."
    ids = set(range(expected))
    if (set(samples["sample_id"]) != ids or set(results["sample_id"]) != ids
            or not ids.issubset(completed_ids)):
        return None, f"Complete Sobol design required ({len(ids & set(results['sample_id']) & completed_ids)}/{expected} successful results)."
    ordered = results.set_index("sample_id").sort_index()
    try:
        values = ordered[list(OUTPUT_COLUMNS)].to_numpy(dtype=float)
    except (TypeError, ValueError):
        return None, "Sobol requires numeric scalar outputs for every member."
    if not np.isfinite(values).all():
        return None, "Sobol requires finite scalar outputs for every member."
    return ordered, ""
