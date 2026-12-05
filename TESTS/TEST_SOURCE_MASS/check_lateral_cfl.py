#!/usr/bin/env python3
"""Check the production lateral inlet CFL and one-layer destination in paired runs.

Independent references use the prescribed uniform-mixture inlet and the
actual accepted left-endpoint time quadrature, not solver-derived fluxes.
"""
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np

from make_cases import TEMPLATE, bcs, flat_dem

DX, N, END, OUTPUT = 2.0, 12, 0.8, 0.2
CFL, MAX_DT, H, U, XS, WIDTH = 0.2, 0.5, 1.0, 15.0, 0.8, 11.0
T, CP_A, CP_S, R_A, P, RHO_S = 300.0, 998.0, 1000.0, 287.051, 101300.0, 2000.0
RHO_A = P / (R_A * T)
RHO = 1.0 / (XS / RHO_S + (1.0 - XS) / RHO_A)
WAVE = U + math.sqrt(9.81 * (RHO - RHO_A) / RHO * H)
MFR = RHO * H * U * WIDTH
HEAT_PER_MASS = (XS * CP_S + (1.0 - XS) * CP_A) * T
TOL = 1.e-9  # Existing TEST_SOURCE_MASS relative budget bound.
CONSTANT = (1.0, 1.0, 0.0, 1.0)
PULSED = (0.4, 0.3, 0.08, 0.65)
STEPS = re.compile(
    r"TIMESTEP_DIAG step=\s*(\d+)\s+t=\s*(\S+)\s+cfl_dt=\s*(\S+)"
    r"\s+accepted_dt=\s*(\S+)\s+max_a_x=\s*(\S+)\s+max_a_y=\s*(\S+)"
)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def close(actual, expected, scale, label):
    require(abs(actual - expected) <= TOL * max(1.0, scale),
            f"{label}: actual={actual:.16e}, expected={expected:.16e}")


def coefficient(t, window):
    period, active, ramp, cutoff = window
    if t >= cutoff:
        return 0.0
    phase = t % period
    if ramp == 0:
        return float(phase <= active)
    if phase < ramp:
        return 0.5 * (1.0 - math.cos(math.pi * phase / ramp))
    if phase <= active - ramp:
        return 1.0
    if phase <= active:
        return 0.5 * (1.0 + math.cos(math.pi * ((phase - active) / ramp + 1.0)))
    return 0.0


def prepare(directory, side, policy, layers, destination, process, window):
    directory.mkdir(parents=True)
    coord = "Y" if side in ("W", "E") else "X"
    source = (
        "&LATERAL_SOURCE_PARAMETERS\n"
        f" SOURCE_SIDE='{side}', {coord}1_SOURCE=6.5, {coord}2_SOURCE=17.5,\n"
        f" H_SOURCE={H}, VEL_SOURCE={U}, T_SOURCE={T}, XS_SOURCE={XS},\n"
        " TIME_PARAM=" + ",".join(map(str, window)) + ",\n"
    )
    if destination is not None:
        source += f" SOURCE_LAYER={destination},\n"
    source += " /\n"
    flags = f" GAS_FLAG=T,\n LIQUID_FLAG=F,\n LATERAL_SOURCE_FLAG=T,\n N_LAYERS={layers},\n"
    boundaries = bcs()
    if layers == 2:
        boundaries = "".join(boundaries.replace("_BOUNDARY_CONDITIONS", f"_L{layer}_BOUNDARY_CONDITIONS")
                             for layer in (1, 2))
    text = TEMPLATE.format(name="lateral_cfl", t_end=END, dt_out=OUTPUT, x0=0.0, y0=0.0,
                           n=N, dx=DX, flags=flags, bcs=boundaries, source=source)
    text = text.replace(" VERBOSE_LEVEL=0,", " VERBOSE_LEVEL=0,\n SERIAL_FLAG=F,\n"
                        " CONSERVATION_BUDGET_DIAGNOSTIC_FLAG=T,")
    text = text.replace(" DT0 = 1.0E-4,", " DT0=0.1D0,")
    text = text.replace(" CFL= 0.2D0,", f" CFL={CFL},\n CFL_POLICY='{policy}',")
    if layers == 2:
        text = text.replace("&TEMPERATURE_PARAMETERS\n /\n", "".join(
            f"&TEMPERATURE_L{layer}_PARAMETERS\n THERMAL_L{layer}%THERMAL_COOLING_FLAG=F,\n /\n"
            f"&RHEOLOGY_L{layer}_PARAMETERS\n RHEOLOGY_L{layer}%RHEOLOGY_MODEL='none',\n /\n"
            for layer in (1, 2)))
        mass = re.search(r"&MASS_EXCHANGE_PARAMETERS\n.*? /\n", text, re.S).group()
        text = text.replace(mass, "".join(
            mass.replace("&MASS_EXCHANGE_PARAMETERS", f"&MASS_EXCHANGE_L{layer}_PARAMETERS")
                .replace("MASS_EXCHANGE%", f"MASS_EXCHANGE_L{layer}%")
            for layer in (1, 2)))
        text += ("&INTERLAYER_PARAMETERS\n"
                 f" INTERLAYER_MASS_EXCHANGE%SETTLING_FLAG={'T' if process == 'settling' else 'F'},\n"
                 f" INTERLAYER_MASS_EXCHANGE%ELUTRIATION_FLAG={'T' if process == 'elutriation' else 'F'},\n"
                 " INTERLAYER_MASS_EXCHANGE%METHOD='EXPLICIT',\n"
                 " INTERLAYER_MASS_EXCHANGE%GROUP=4,\n"
                 " INTERLAYER_MASS_EXCHANGE%ELUTRIATION_SOLID_VOLUME_FRACTION=0.001,\n"
                 " INTERLAYER_MASS_EXCHANGE%ELUTRIATION_EFFICIENCY=0.05,\n"
                 " INTERLAYER_MASS_EXCHANGE%SHEAR_INTERLAYER=0.01,\n"
                 " INTERLAYER_MASS_EXCHANGE%SHEAR_SURFACE=0.001,\n"
                 " INTERLAYER_MASS_EXCHANGE%ROUSE_CRITICAL=10.0,\n"
                 " INTERLAYER_MOMENTUM_EXCHANGE%CHEZY_DRAG_COEFF=0.0,\n /\n")
    (directory / "IMEX_SfloW2D.inp").write_text(text)
    flat_dem(directory / "flat_dem.asc", 0.0, 0.0, N, DX)


def packing_evidence(log):
    """Retain the first stage witnesses and the history of the rejected cell."""
    faces, transitions = [], []
    current = None
    for line in log.splitlines():
        if line.startswith("PACKING_FACE t="):
            current = [line]
            faces.append(current)
        elif line.startswith("PACKING_DIAG stage="):
            current = [line]
            transitions.append(current)
        elif current is not None and line.startswith("PACKING_"):
            current.append(line)
        else:
            current = None
    header = [line for line in log.splitlines() if line.startswith("PACKING_DIAGNOSTICS ")]
    failure = re.search(r"INTERLAYER_FIRST_FAILURE cell=\s*(\d+)\s+(\d+)", log)
    cell_records = []
    if failure:
        j, k = failure.groups()
        cell_pattern = re.compile(rf"\bcell=\s*{j}\s+{k}\s")
        cell_records = [record for record in transitions if cell_pattern.search(record[0])]
    relevant = cell_records[:2] + cell_records[-4:] if cell_records else transitions[-3:]
    selected = faces[:3] + transitions[:4] + relevant
    unique = []
    seen = set()
    for record in selected:
        key = tuple(record)
        if key not in seen:
            seen.add(key)
            unique.extend(record)
    return "\n".join(header + unique)


def execute(exe, directory, threads, invalid=False, diagnostics=None):
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
               IMEX_TIMESTEP_DIAGNOSTICS="all")
    env.setdefault("IMEX_PACKING_DIAGNOSTICS", "1")
    if diagnostics is not None:
        env["IMEX_PACKING_DIAGNOSTICS"] = "1" if diagnostics else "0"
    with (directory / "run.log").open("w") as stream:
        result = subprocess.run([str(exe)], cwd=directory, env=env, stdout=stream,
                                stderr=subprocess.STDOUT, timeout=120, check=False)
    log = (directory / "run.log").read_text()
    if invalid:
        require(result.returncode != 0 and "SOURCE_LAYER must be between 1 and N_LAYERS" in log,
                f"{directory}: invalid destination was not rejected as expected")
        require(not (directory / "OUTPUT").exists(), "invalid destination created output")
        return None
    if result.returncode != 0:
        raise AssertionError(f"{directory}: solver failed\n"
                             f"Packing stage evidence:\n{packing_evidence(log)}\n"
                             f"Final log:\n{log[-6000:]}")
    require(("PACKING_DIAGNOSTICS precision=" in log) == (env["IMEX_PACKING_DIAGNOSTICS"] == "1"),
            f"{directory}: packing diagnostic startup setting not respected")
    require(re.search(rf"Parallel run: number of threads used\s+{threads}\b", log) is not None,
            f"{directory}: configured OpenMP team size not reported")
    rows = np.array([[float(value) for value in match.groups()] for match in STEPS.finditer(log)])
    require(rows.ndim == 2 and rows.shape[1] == 6 and len(rows) > 0,
            f"{directory}: missing timestep records")
    require(np.all(np.isfinite(rows)) and np.all(rows[:, 3] > 0), "invalid accepted steps")
    require(np.array_equal(rows[:, 0], np.arange(1, len(rows) + 1)), "incomplete timestep history")
    require(np.allclose(rows[1:, 1], rows[:-1, 1] + rows[:-1, 3], rtol=0, atol=1.e-12),
            "noncontiguous accepted times")
    close(rows[-1, 1] + rows[-1, 3], END, 1.0, "final accepted time")
    return rows


def check(exe, root, name, side, policy, layers, destination, process, window, threads, diagnostics=None):
    directory = root / name
    prepare(directory, side, policy, layers, destination, process, window)
    rows = execute(exe, directory, threads, diagnostics=diagnostics)
    dest = 1 if destination is None else destination
    expected = math.fsum(MFR * dt * coefficient(t, window)**1.5 for _, t, _, dt, _, _ in rows)
    require(expected > 0, "no prescribed inflow")
    for _, t, proposal, dt, _, _ in rows:
        coeff = coefficient(t, window)
        bound = MAX_DT if coeff == 0 else min(MAX_DT, CFL * DX / (WAVE * math.sqrt(coeff)))
        require(0 < dt <= proposal + 1.e-12 and proposal <= bound + 1.e-12,
                f"{name}: CFL ignores inlet at t={t}: {proposal} > {bound}")
    if layers == 1 and window == CONSTANT:
        normal = 4 if side in ("W", "E") else 5
        close(rows[0, normal], WAVE, WAVE, "initial inlet characteristic speed")
        close(rows[0, 2], CFL * DX / WAVE, 1.0, "first dry-domain CFL")
    output = directory / "OUTPUT/lateral_cfl"
    with (output / "diagnostics/conservation_budget.csv").open(newline="") as stream:
        ledger = [{key: float(value) for key, value in row.items()} for row in csv.DictReader(stream)]
    require(len(ledger) == round(END / OUTPUT) + 1, "incomplete conservation ledger")
    snapshots = []
    for index, row in enumerate(ledger):
        state = []
        for layer in range(1, layers + 1):
            slot = "" if layers == 1 else f"_L{layer}"
            matches = list((output / "snapshots").glob(f"*/lateral_cfl{slot}_{index:04d}.q_2d"))
            require(len(matches) == 1, f"{name}: missing or duplicate snapshot")
            data = np.loadtxt(matches[0], ndmin=2)
            require(data.shape[0] == N*N and data.shape[1] >= 7, "unexpected conservative fields")
            require(np.all(np.isfinite(data)), "nonfinite fields")
            require(np.all(data[:, [2, 5, 6]] >= 0), "negative mass, sensible heat or solids")
            require(np.all(data[:, 6] <= data[:, 2]), "solid inventory exceeds mixture mass")
            state.append(data[:, 2:])
            suffix = "" if layers == 1 else f"_l{layer}"
            close(DX**2 * data[:, 2].sum(), row["mobile_mass" + suffix], expected, "mass inventory")
            close(DX**2 * data[:, 5].sum(), row["mobile_thermal_energy" + suffix],
                  expected * HEAT_PER_MASS, "thermal inventory")
            if layers == 2 and layer != dest:
                require(row["boundary_mass_in" + suffix] == 0 and
                        row["boundary_thermal_energy_in" + suffix] == 0,
                        "boundary source directly supplies the wrong layer")
                if process == "none":
                    require(np.all(data[:, 2:7] == 0), "unfed layer changed without exchange")
        snapshots.append(np.stack(state))
        require(row["injected_mass"] == 0, "lateral injection was booked as a volumetric source")
        close(row["system_mass_residual"], 0, expected, "system mass residual")
        close(row["system_thermal_residual"], 0, expected * HEAT_PER_MASS, "system heat residual")
    final = ledger[-1]
    close(final["time"], END, 1.0, "final ledger time")
    close(final["boundary_mass_in"], expected, expected, "prescribed external mass")
    close(final["boundary_thermal_energy_in"], expected * HEAT_PER_MASS,
          expected * HEAT_PER_MASS, "prescribed external sensible heat")
    inventory = DX**2 * snapshots[-1].sum(axis=(0, 1))
    # Report the measured budget before checking the independent inlet balance.
    # An impermeable boundary does not exclude the atmospheric buoyancy sink.
    print(f"BUDGET {name}: mobile mass={inventory[0]:.16e}, prescribed={expected:.16e}; "
          f"solid mass={inventory[4]:.16e}, prescribed solids={expected * XS:.16e}; "
          f"mobile heat={inventory[3]:.16e}, prescribed heat={expected * HEAT_PER_MASS:.16e}",
          flush=True)
    suffixes = ("", "_l1", "_l2") if layers == 2 else ("",)
    for suffix in suffixes:
        mass_fields = ("initial_mobile_mass", "mobile_mass", "boundary_mass_in",
                       "sea_mass_removed", "injected_mass", "exchange_mass_change",
                       "interlayer_mass_change", "darcy_mass_change", "buoyancy_mass_change",
                       "lava_deposition_mass_change", "solid_deposition_transfer",
                       "solid_erosion_transfer", "source_mass_residual", "mobile_mass_residual")
        heat_fields = ("initial_mobile_thermal_energy", "mobile_thermal_energy",
                       "boundary_thermal_energy_in", "sea_thermal_energy_removed",
                       "injected_thermal_energy", "exchange_thermal_change",
                       "atmospheric_heat_input", "ground_mobile_heat_input",
                       "deposit_contact_heat_input", "interlayer_heat_change",
                       "darcy_heat_change", "buoyancy_heat_change", "lava_deposition_heat_change",
                       "source_thermal_residual", "mobile_thermal_residual")
        for label, fields in (("mass", mass_fields), ("heat", heat_fields)):
            entries = " ".join(f"{key}={final[key + suffix]:.16e}" for key in fields)
            print(f"BUDGET {name}{suffix or '_total'} {label}: {entries}", flush=True)
    # The existing buoyancy finalization may remove particle-free ambient
    # carrier after interlayer exchange. Its signed ledger contribution is
    # external, not an imbalance of the paired transfer. The reference
    # inflow remains independent of the solver's boundary and sink ledger.
    buoyancy_mass = final["buoyancy_mass_change"]
    buoyancy_heat = final["buoyancy_heat_change"]
    require(buoyancy_mass <= 0.0 and buoyancy_heat <= 0.0, "buoyancy removal has a positive contribution")
    close(buoyancy_heat, buoyancy_mass * CP_A * T, expected * HEAT_PER_MASS,
          "removed ambient carrier sensible heat")
    if process == "none":
        # Preserve the original stronger inventory check for isolated inlets.
        close(buoyancy_mass, 0, expected, "isolated inlet buoyancy mass")
        close(buoyancy_heat, 0, expected * HEAT_PER_MASS, "isolated inlet buoyancy heat")
        close(inventory[0], expected, expected, "total mixture mass")
        close(inventory[3], expected * HEAT_PER_MASS, expected * HEAT_PER_MASS, "total sensible heat")
    else:
        close(inventory[0] - buoyancy_mass, expected, expected, "mixture mass including buoyancy removal")
        close(inventory[3] - buoyancy_heat, expected * HEAT_PER_MASS, expected * HEAT_PER_MASS,
              "sensible heat including buoyancy removal")
    close(inventory[4], expected * XS, expected * XS, "total solid mass")
    if layers == 2:
        other = 3 - dest
        close(final[f"boundary_mass_in_l{dest}"], expected, expected, "destination inflow")
        if process != "none":
            require(final[f"mobile_mass_l{other}"] > 0 and
                    final[f"interlayer_mass_change_l{other}"] > 0 and
                    final[f"interlayer_mass_change_l{dest}"] < 0,
                    "interlayer exchange did not populate the initially dry recipient")
        close(final["interlayer_mass_change_l1"] + final["interlayer_mass_change_l2"],
              0, expected, "paired mass antisymmetry")
        close(final["interlayer_heat_change_l1"] + final["interlayer_heat_change_l2"],
              0, expected * HEAT_PER_MASS, "paired heat antisymmetry")
    print(f"PASS {name}: {len(rows)} steps, first CFL={rows[0,2]:.9e}, "
          f"mass={inventory[0]:.9e}, buoyancy_removed={-buoyancy_mass:.9e}, "
          f"prescribed={expected:.9e}", flush=True)
    return rows, np.stack(snapshots)


def main():
    exe, root = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    root.mkdir(parents=True)
    threads = int(os.environ.get("OMP_NUM_THREADS", "1"))
    for side in "WESN":
        for policy in ("directional_min", "combined"):
            check(exe, root, f"single_{side}_{policy}", side, policy, 1, None,
                  "none", CONSTANT, threads)
    check(exe, root, "single_pulsed", "W", "combined", 1, 1, "none", PULSED, threads)
    for dest in (1, 2):
        isolated = check(exe, root, f"paired_l{dest}_isolated", "W", "combined", 2, dest,
                         "none", CONSTANT, threads)
        if dest == 1 and os.environ.get("IMEX_PACKING_DIAGNOSTICS", "1") == "1":
            unobserved = check(exe, root, "paired_l1_isolated_diagnostics_off", "W", "combined", 2, 1,
                               "none", CONSTANT, threads, diagnostics=False)
            require(np.array_equal(isolated[0], unobserved[0]) and np.array_equal(isolated[1], unobserved[1]),
                    "packing diagnostics changed the timestep history or conservative fields")
            print("PASS: packing observation on/off preserves the accepted state and timesteps", flush=True)
        process = "elutriation" if dest == 1 else "settling"
        args = ("W", "combined", 2, dest, process, CONSTANT)
        one = check(exe, root, f"{process}_1thread", *args, 1)
        four = check(exe, root, f"{process}_4threads", *args, 4)
        require(np.array_equal(one[0], four[0]) and np.array_equal(one[1], four[1]),
                f"{process}: thread-dependent timestep history or conservative fields")
    for layers, dest in ((1, 2), (2, 0), (2, 3)):
        directory = root / f"invalid_{layers}_{dest}"
        prepare(directory, "W", "combined", layers, dest, "none", CONSTANT)
        execute(exe, directory, threads, invalid=True)
    print("PASS: lateral inlet CFL, single-destination paired mass exchange and input validation")


if __name__ == "__main__":
    main()
