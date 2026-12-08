"""Compare production spatial arrays with the pinned independent KT reference.

The explicit Python core and retained IMEX code have different 2-D timestep
combination policies. Directional bounds are strict comparisons; the combined
policy difference is quantified, never relabeled as reference agreement.
"""

import argparse
from dataclasses import replace
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

from coupled_characteristic_audit import run as audit_coupled_characteristics

REFERENCE = Path(__file__).parent / "reference"
CORE_HASHES = {
    "hp_pccu_1d_core.py": "c35f8ec13f1b0c8e93eb1e31c02e6308bcf679bf182bd00eb265ca3f54ee7f38",
    "hp_pccu_2d_core.py": "c63331366cadf9f04d802a3f058088b9c175399b2d6dc7015068a0ad110f1577",
    "kt_python_2d_core.py": "5e06faed301747638af0c83d06e19fc057236a7390a6deac21afe65583cd5640",
}
for filename, checksum in CORE_HASHES.items():
    if hashlib.sha256((REFERENCE / filename).read_bytes()).hexdigest() != checksum:
        raise AssertionError(f"unapproved reference core: {filename}")
sys.path.insert(0, str(REFERENCE))
import hp_pccu_2d_core as core  # noqa: E402
import kt_python_2d_core as kt  # noqa: E402

NX, NY = 18, 16
DX, DY = 0.75, 1.25
THERMAL_FACTOR = 300.0 * 4180.0
EPS = np.finfo(np.float64).eps


def fixture(name):
    """Deterministic Q1 beds/states with a constant collar for common boundary semantics."""
    rng = np.random.Generator(np.random.PCG64(20261009))
    x, y = np.meshgrid(np.arange(NX + 1), np.arange(NY + 1))
    vx = np.clip((np.minimum(x, NX - x) - 4) / 2.0, 0, 1)
    vy = np.clip((np.minimum(y, NY - y) - 4) / 2.0, 0, 1)
    envelope = vx * vy
    vertices = np.ones((NY + 1, NX + 1))
    if "smooth" in name:
        vertices += envelope * (0.25*np.sin(0.4*x) + 0.15*np.cos(0.5*y) + 0.02*x*y)
    elif "rough" in name or "drainage" in name or "compact" in name:
        vertices += 2.0 * envelope * rng.uniform(-1, 1, vertices.shape)
    elif "ramp" in name:
        vertices += 4.0 * envelope * ((x >= 9) & (y >= 7))
    bed = core.continuous_q1_bed_geometry(vertices)
    xc, yc = np.meshgrid(np.arange(NX) + 0.5, np.arange(NY) + 0.5)
    ec = np.clip((np.minimum(xc, NX-xc)-4)/2.0, 0, 1) * np.clip((np.minimum(yc, NY-yc)-4)/2.0, 0, 1)
    if name.startswith("lake"):
        h = np.max(bed.B_center) + 2.0 - bed.B_center
        u = np.zeros_like(h); v = np.zeros_like(h)
    else:
        h = 0.7 + ec*(0.12*np.sin(0.7*xc) + 0.08*np.cos(0.4*yc))
        u = ec*(0.7*np.sin(0.4*xc) + 0.2*np.cos(0.3*yc))
        v = ec*(-0.5*np.cos(0.6*yc) + 0.15*np.sin(0.2*xc))
        if name == "dynamic_oblique_smooth":
            # Equal speed magnitude with a changing direction, spanning the blend band.
            angle = 0.2 + 0.9*xc/NX
            speed = ec*1.35*np.sqrt(9.81*h)
            u, v = speed*np.cos(angle), speed*np.sin(angle)
        elif name == "dynamic_drainage":
            h = 0.7 + ec*(0.003 + 0.002*rng.random(h.shape) - 0.7)
        elif name == "dynamic_compact":
            support = (xc-NX/2)**2 + (yc-NY/2)**2 < 1.9**2
            h = support * (0.3 + 0.15*rng.random(h.shape))
    q = core.state2d_from_h_alpha_uv(h, np.zeros_like(h), u, v,
                                  core.SolverParams(rho_a=1.2, eps_sing=1e-8))
    return vertices, bed, q


def write_fixture(path, vertices, q, slope, curvature, limiter):
    """Write generated numeric input, not a production solver input schema."""
    production = np.zeros((NY, NX, 5))
    production[..., :3] = q[..., :3]
    production[..., 3] = THERMAL_FACTOR*q[..., 0]
    production[..., 4] = q[..., 3]
    with path.open("w") as stream:
        stream.write(f"{NX} {NY} {int(slope)} {int(curvature)} {limiter}\n{DX:.17g} {DY:.17g}\n")
        np.savetxt(stream, vertices.reshape(-1, 1), fmt="%.17g")
        np.savetxt(stream, production.reshape(-1, 1), fmt="%.17g")


def read_payload(path):
    """Decode the five-component primitive stream; Fortran variable-first is a C-last NumPy view."""
    raw = np.fromfile(path, dtype=np.float64)
    fields = {}
    cursor = 0

    def take(name, shape):
        nonlocal cursor
        count = int(np.prod(shape))
        fields[name] = raw[cursor:cursor+count].reshape(shape)
        cursor += count

    take("dt", (1,))
    for name, components in (("q", 5), ("qp", 5), ("spatial", 5), ("sources", 5)):
        take(name, (NY, NX, components))
    take("active", (NY, NX))
    take("vertices", (NY+1, NX+1))
    take("bed", (NY, NX)); take("bed_x", (NY, NX+1)); take("bed_y", (NY+1, NX))
    for name in ("bx", "by", "bxx", "bxy", "byy", "G"):
        take(name, (NY, NX))
    take("Gx", (NY, NX+1)); take("Gy", (NY+1, NX))
    for name, shape in (("ax_minus", (NY, NX+1)), ("ax_plus", (NY, NX+1)),
                        ("ay_minus", (NY+1, NX)), ("ay_plus", (NY+1, NX))):
        take(name, shape)
    for name, shape in (("xL", (NY, NX+1)), ("xR", (NY, NX+1)),
                        ("yB", (NY+1, NX)), ("yT", (NY+1, NX))):
        take("q_"+name, shape+(5,))
    for name, shape in (("xL", (NY, NX+1)), ("xR", (NY, NX+1)),
                        ("yB", (NY+1, NX)), ("yT", (NY+1, NX))):
        take("qp_"+name, shape+(5,))
    for name, shape in (("xL", (NY, NX+1)), ("xR", (NY, NX+1)),
                        ("yB", (NY+1, NX)), ("yT", (NY+1, NX))):
        take("eta_"+name, shape)
    for name, shape in (("xL", (NY, NX+1)), ("xR", (NY, NX+1)),
                        ("yB", (NY+1, NX)), ("yT", (NY+1, NX))):
        take("h_froude_"+name, shape)
    if cursor != len(raw) or not np.all(np.isfinite(raw)):
        raise AssertionError("incorrect stream length or nonfinite payload")
    return fields


def compare(fields, q, vertices, bed, params, name, reconstruction="froude_blend"):
    """Compare active production cells/faces against the independent KT operator."""
    reference_params = kt.Parameters(
        rho_c=params.rho_c, rho_s=params.rho_s, rho_a=params.rho_a, g=params.g,
        eps_sing=params.eps_sing, dry_h_tol=params.dry_h_tol, speed_eps=params.speed_eps,
        theta=params.theta, limiter=params.limiter, reconstr_coeff=params.reconstr_coeff,
        reconstruction=reconstruction, slope_correction=params.slope_correction,
        curvature_term=params.curvature_term, cfl=params.cfl)
    expected_rhs, diagnostics = kt.rhs(
        q, vertices, DX, DY, reference_params, return_diagnostics=True)
    dt_x = params.cfl*DX/float(np.max(np.maximum(-diagnostics["x"]["a_minus"],
                                                  diagnostics["x"]["a_plus"])))
    dt_y = params.cfl*DY/float(np.max(np.maximum(-diagnostics["y"]["a_minus"],
                                                  diagnostics["y"]["a_plus"])))
    expected_dt = 1.0/(1.0/dt_x+1.0/dt_y)
    active = fields["active"] > 0
    for side in ("xL", "xR", "yB", "yT"):
        if not np.all(np.isfinite(fields["qp_"+side])):
            raise AssertionError(f"{name}: primitive_trace_finite")
    if name == "dynamic_compact" and (np.all(active) or not np.any(active & (fields["qp"][..., 0] == 0))):
        raise AssertionError("compact fixture did not exercise sparse and dry active worksets")
    fx = np.zeros((NY, NX+1), dtype=bool); fy = np.zeros((NY+1, NX), dtype=bool)
    fx[:, :-1] |= active; fx[:, 1:] |= active
    fy[:-1, :] |= active; fy[1:, :] |= active
    errors = {}

    def check(label, actual, expected, mask=None, scale=None):
        actual, expected = np.broadcast_arrays(np.asarray(actual), np.asarray(expected))
        if mask is not None:
            actual = actual[mask]; expected = expected[mask]
        if not actual.size or not np.all(np.isfinite(actual)) or not np.all(np.isfinite(expected)):
            raise AssertionError(f"{name}: invalid comparison {label}")
        magnitude = max(1.0, float(np.max(np.abs(expected)))) if scale is None else max(1.0, scale)
        error = float(np.max(np.abs(actual-expected)))
        errors[label] = error/magnitude
        if error > 8192*EPS*magnitude:
            index = np.unravel_index(int(np.argmax(np.abs(actual-expected))), actual.shape)
            raise AssertionError(f"{name}: {label}, error={error:.17g}, limit={8192*EPS*magnitude:.17g}, "
                                 f"index={index}, actual={actual[index]}, expected={expected[index]}")

    check("bed_centers", fields["bed"], bed.B_center)
    check("bed_x_faces", fields["bed_x"], bed.Bx_face)
    check("bed_y_faces", fields["bed_y"], bed.By_face)
    if params.slope_correction or params.curvature_term:
        sg = core.build_slope_geometry_2d(bed, DX, DY)
        for label, attr in (("bx", "Bx_center"), ("by", "By_center"), ("bxx", "Bxx_center"),
                            ("bxy", "Bxy_center"), ("byy", "Byy_center")):
            check("geometry_"+label, fields[label], getattr(sg, attr))
        expected_g = sg.G_center if params.slope_correction else np.ones((NY, NX))
        expected_gx = sg.Gx_face if params.slope_correction else np.ones((NY, NX+1))
        expected_gy = sg.Gy_face if params.slope_correction else np.ones((NY+1, NX))
    else:
        expected_g = np.ones((NY, NX)); expected_gx = np.ones((NY, NX+1)); expected_gy = np.ones((NY+1, NX))
    check("G_center", fields["G"], expected_g)
    check("G_x_faces", fields["Gx"], expected_gx)
    check("G_y_faces", fields["Gy"], expected_gy)

    # The production driver explicitly clears cells outside its active workset.
    if np.any(~active):
        check("inactive_production_spatial", fields["spatial"][~active], 0.0)
    rhs = -fields["spatial"] + fields["sources"]
    hmax = float(np.max(kt.primitive(q, reference_params)[0]))
    lake_scale = params.rho_c*params.g*max(1.0, hmax*hmax)/min(DX, DY)
    for production_index, reference_index, label in ((0, 0, "mass"), (1, 1, "momentum_x"),
                                                     (2, 2, "momentum_y"), (4, 3, "solid")):
        check("residual_"+label, rhs[..., production_index], expected_rhs[..., reference_index], active,
              lake_scale if name.startswith("lake") else None)
    check("thermal_transport", fields["spatial"][..., 3]/THERMAL_FACTOR, fields["spatial"][..., 0], active)
    check("no_thermal_source", fields["sources"][..., 3], 0.0, active)
    check("no_mass_source", fields["sources"][..., 0], 0.0, active)
    check("closed_collar_mass_budget", np.sum(rhs[..., 0])*DX*DY, 0.0,
          scale=float(np.sum(np.abs(rhs[..., 0]))*DX*DY))
    if params.curvature_term:
        without_curvature = replace(reference_params, curvature_term=False)
        rhs_without_curvature = kt.rhs(q, vertices, DX, DY, without_curvature)
        expected_curvature = expected_rhs-rhs_without_curvature
    else:
        expected_curvature = np.zeros_like(expected_rhs)
    check("curvature_x", fields["sources"][..., 1], expected_curvature[..., 1], active)
    check("curvature_y", fields["sources"][..., 2], expected_curvature[..., 2], active)
    if name.startswith("lake"):
        check("lake_residual_zero", rhs[..., :3], 0.0, active, lake_scale)

    for normal, mask, sides in (("x", fx, ("L", "R")),
                                 ("y", fy, ("B", "T"))):
        direction = diagnostics[normal]
        for label, attr in (("minus", "a_minus"), ("plus", "a_plus")):
            check(f"wave_{normal}_{label}", fields[f"a{normal}_{label}"], direction[attr], mask)
        for side, reference_side in zip(sides, ("L", "R")):
            actual_qp = fields[f"qp_{normal}{side}"]
            if np.any(actual_qp[..., 0][mask] < 0.0):
                raise AssertionError("negative final production trace thickness")
            depth = direction["hL" if reference_side == "L" else "hR"]
            eta = direction["etaL" if reference_side == "L" else "etaR"]
            check(f"trace_{normal}{side}_selected_depth",
                  fields[f"h_froude_{normal}{side}"], depth, mask)
            check(f"trace_{normal}{side}_eta", fields[f"eta_{normal}{side}"], eta, mask)
            check(f"primitive_{normal}{side}_temperature", actual_qp[..., 3], 300.0, mask)

    # The selected-depth reconstruction no longer enforces equality of the
    # arithmetic face-momentum mean with the cell-centred conservative moment.
    # That property belonged to the removed five-point HP correction. Instead,
    # check the actual production invariant: both reconstructed conservative
    # momenta use the independently limited primitive face velocities and the
    # *same* nonnegative trace mass. This detects inconsistent h*u and h*v
    # construction without reinstating the obsolete mean constraint.
    for normal, mask, sides in (("x", fx, ("L", "R")),
                                ("y", fy, ("B", "T"))):
        for side in sides:
            qc = fields[f"q_{normal}{side}"]
            qp = fields[f"qp_{normal}{side}"]
            for component, velocity, direction in ((1, 1, "u"), (2, 2, "v")):
                check(f"trace_{normal}{side}_momentum_{direction}_from_velocity",
                      qc[..., component], qc[..., 0]*qp[..., velocity], mask)
            # The single-solid closure must use the same mass density on all
            # conservative components; its mass fraction is zero in this fixture.
            check(f"trace_{normal}{side}_zero_solid", qc[..., 4], 0.0, mask)

    check("directional_dt_x",
          params.cfl*DX/float(np.max(np.maximum(-fields["ax_minus"], fields["ax_plus"]))), dt_x)
    check("directional_dt_y",
          params.cfl*DY/float(np.max(np.maximum(-fields["ay_minus"], fields["ay_plus"]))), dt_y)
    actual_dt = float(fields["dt"][0])
    check("retained_IMEX_dt_policy", actual_dt, min(dt_x, dt_y))
    policy_ratio = actual_dt/float(expected_dt)
    if not 1.0 < policy_ratio <= 2.0+8192*EPS:
        raise AssertionError("unexpected CFL combination-policy relationship")
    return {
        "maximum_scaled_errors": errors, "active_cells": int(np.sum(active)),
        "dry_active_cells": int(np.sum(active & (fields["qp"][..., 0] == 0))),
        "inactive_cells": int(np.sum(~active)), "dt_IMEX": actual_dt,
        "dt_reference_SSPRK2": float(expected_dt), "dt_x": dt_x, "dt_y": dt_y,
        "timestep_ratio_IMEX_over_reference": policy_ratio,
        "combined_CFL_policy_matches_reference": False,
        "minimum_G": float(np.min(fields["G"])),
        "minimum_raw_Euler_mass_at_IMEX_dt": float(np.min(fields["q"][..., 0]+actual_dt*rhs[..., 0])),
        "scope": "Fixed one-component liquid closure, shared constant boundary collar, no IMEX advancement.",
    }


def negative_controls(fields, q, vertices, bed, params):
    """Require diagnostic failures for deliberate residual/trace/geometry/speed/CFL errors."""
    mutations = (
        ("residual_mass", "spatial", (8, 9, 0), 1.0),
        ("trace_xL_momentum_v_from_velocity", "q_xL", (8, 9, 2), 1.0),
        ("primitive_trace_finite", "qp_xL", (8, 9, 1), float("inf")),
        ("G_x_faces", "Gx", (8, 9), 0.1),
        ("wave_x_plus", "ax_plus", (8, 9), 0.1),
        ("retained_IMEX_dt_policy", "dt", (0,), 0.01),
        ("inactive_production_spatial", "active", (8, 9), -1.0),
    )
    for label, field, index, amount in mutations:
        bad = {key: value.copy() for key, value in fields.items()}
        bad[field][index] += amount
        try:
            compare(bad, q, vertices, bed, params, "dynamic_rough")
        except AssertionError as error:
            if label not in str(error):
                raise AssertionError(f"negative control {label} failed for a different reason: {error}") from error
        else:
            raise AssertionError(f"negative control did not detect {label}")
    print(f"PASS: {len(mutations)} spatial comparator negative controls", flush=True)


def main():
    audit_coupled_characteristics()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("profile")
    parser.add_argument("--case", choices=("lake_flat", "lake_smooth", "lake_rough", "lake_ramp", "dynamic_smooth",
                                           "dynamic_rough", "dynamic_drainage", "dynamic_compact", "dynamic_oblique_smooth"))
    parser.add_argument("--require-reference-timestep", action="store_true",
                        help="fail unless the full combined 2-D timestep matches the explicit reference")
    args = parser.parse_args()
    cases = [args.case] if args.case else ["lake_flat", "lake_smooth", "lake_rough", "lake_ramp", "dynamic_smooth",
                                         "dynamic_rough", "dynamic_drainage", "dynamic_compact", "dynamic_oblique_smooth"]
    for reconstruction, selected_cases in (("froude_blend", cases),
                                           ("froude_blend_isotropic", [n for n in cases
                                                                     if n == "dynamic_oblique_smooth"])):
        payloads = {}
        for name in selected_cases:
            vertices, bed, q = fixture(name)
            for slope, curvature in ((False, False), (True, False), (False, True), (True, True)):
                tag = f"{name}-G{int(slope)}-C{int(curvature)}"
                if reconstruction == "froude_blend_isotropic":
                    tag += "-isotropic"
                params = core.SolverParams(rho_a=1.2, eps_sing=1e-8, slope_correction=slope,
                                           curvature_term=curvature)
                results = []
                paths = []
                for threads in (1, 4):
                    directory = Path(tag)/f"threads-{threads}"
                    directory.mkdir(parents=True)
                    write_fixture(directory/"fixture.inp", vertices, q, slope, curvature, params.limiter)
                    environment = {**os.environ, "OMP_NUM_THREADS": str(threads), "OMP_DYNAMIC": "FALSE"}
                    with (directory/"solver.log").open("w") as log:
                        run = subprocess.run([str(args.executable), str(threads), reconstruction], cwd=directory,
                                             env=environment, stdout=log, stderr=subprocess.STDOUT, timeout=90)
                    if run.returncode:
                        log_path = directory/"solver.log"
                        lines = log_path.read_text().splitlines()
                        witnesses = [line for line in lines
                                     if "INTERLAYER_REJECT" in line
                                     or "INTERLAYER_FIRST_FAILURE" in line]
                        detail = "\n".join(witnesses)
                        tail = "\n".join(lines[-90:])
                        raise AssertionError(
                            f"{tag}, threads={threads}: exit {run.returncode}; full log: {log_path}\n"
                            f"LAST 90 LOG LINES:\n{tail}\n"
                            f"INTERLAYER FAILURE WITNESS (diagnostic values):\n"
                            f"{detail or '(no interlayer witness found)'}"
                        )
                    paths.append(directory/"result.bin")
                    record = compare(read_payload(paths[-1]), q, vertices, bed, params, name, reconstruction)
                    policy_steps=np.fromfile(directory/"cfl_policies.bin",dtype=np.float64)
                    reference_dt=record["dt_reference_SSPRK2"]
                    if policy_steps.shape != (2,) or abs(policy_steps[1]-reference_dt)>8192*EPS*max(1.0,reference_dt):
                        raise AssertionError("combined CFL option disagrees with clean reference")
                    record.update(dt_combined_option=float(policy_steps[1]),
                                  combined_CFL_option_matches_reference=True)
                    record.update(case=tag, profile=args.profile, actual_threads=threads,
                                  reconstruction=reconstruction,
                                  reference_core_sha256=CORE_HASHES,
                                  input_sha256=hashlib.sha256((directory/"fixture.inp").read_bytes()).hexdigest(),
                                  output_sha256=hashlib.sha256(paths[-1].read_bytes()).hexdigest())
                    results.append(record)
                    if threads == 1:
                        payloads[(name, slope, curvature)] = read_payload(paths[-1])
                if paths[0].read_bytes() != paths[1].read_bytes():
                    first = read_payload(paths[0])
                    second = read_payload(paths[1])
                    differing = [key for key in first if first[key].tobytes() != second[key].tobytes()]
                    details = []
                    for key in differing:
                        left, right = first[key], second[key]
                        positions = np.argwhere(left.view(np.uint64) != right.view(np.uint64))
                        position = tuple(int(i) for i in positions[0])
                        details.append(f"{key}{position}: 1-thread={left[position]!r}, 4-thread={right[position]!r}")
                    raise AssertionError(f"{tag}: production 1/4-thread payloads differ: "
                                         + "; ".join(details))
                integrated = [Path(tag)/f"threads-{threads}"/"integrated_lie.bin" for threads in (1, 4)]
                if not integrated[0].is_file() or not integrated[1].is_file():
                    raise AssertionError(f"{tag}: missing integrated two-layer Lie timestep payload")
                if integrated[0].read_bytes() != integrated[1].read_bytes():
                    raise AssertionError(f"{tag}: integrated two-layer Lie state differs between 1 and 4 threads")
                optional = [Path(tag)/f"threads-{threads}"/"optional_lie.bin" for threads in (1, 4)]
                if not optional[0].is_file() or not optional[1].is_file():
                    raise AssertionError(f"{tag}: missing optional-layer Lie timestep payload")
                if optional[0].read_bytes() != optional[1].read_bytes():
                    raise AssertionError(f"{tag}: optional Darcy/OU/thermal Lie state differs between 1 and 4 threads")
                spatial_bc = [Path(tag)/f"threads-{threads}"/"coupled_bc_wetdry.bin" for threads in (1, 4)]
                if not spatial_bc[0].is_file() or not spatial_bc[1].is_file():
                    raise AssertionError(f"{tag}: missing coupled four-side BC and wet/dry payload")
                if spatial_bc[0].read_bytes() != spatial_bc[1].read_bytes():
                    raise AssertionError(f"{tag}: coupled BC/wet/dry/CFL differs between 1 and 4 threads")
                print(f"PASS: {args.profile} {tag}, complete residual/geometry/traces/directional CFL, actual 1/4 threads", flush=True)
                for record in results:
                    print("SPATIAL_EVIDENCE "+json.dumps(record, sort_keys=True, allow_nan=False), flush=True)
                if name == "dynamic_rough" and slope and not curvature:
                    negative_controls(payloads[(name, slope, curvature)], q, vertices, bed, params)
                if args.require_reference_timestep:
                    raise AssertionError(f"combined timestep differs: IMEX={results[0]['dt_IMEX']}, "
                                         f"reference SSPRK2={results[0]['dt_reference_SSPRK2']}")
        # Curvature is a separate source: toggling it cannot alter transport,
        # reconstruction, geometry or characteristic bounds at fixed slope flag.
        for name in selected_cases:
            for slope in (False, True):
                before = payloads[(name, slope, False)]
                after = payloads[(name, slope, True)]
                for key in before:
                    if key == "sources":
                        continue
                    if before[key].tobytes() != after[key].tobytes():
                        raise AssertionError(f"curvature toggle changed spatial field {name}, G={slope}, {key}")
                # Curvature arithmetic can return -0 instead of initialized +0;
                # both are exact zero sources, not a physical equilibrium change.
                if name.startswith("lake") and not np.array_equal(before["sources"],after["sources"]):
                    raise AssertionError("curvature changed lake-at-rest sources")
        print("PASS: curvature is separate; toggling it leaves spatial fields and CFL bitwise unchanged", flush=True)
    print("CFL_POLICY_DIFFERENCE: retained IMEX min(dt_x,dt_y) versus explicit-reference harmonic combination", flush=True)


if __name__ == "__main__":
    main()
