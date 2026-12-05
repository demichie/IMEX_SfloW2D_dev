#!/usr/bin/env python3
"""Finite-time verification of the production Lie integrator on a fixed matrix.

No solver instrumentation, dummy source law, or old time integrator is used.
The conservative output and actual accepted timestep history are the evidence.
"""
import argparse
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "TESTS/TEST_SPATIAL_OPERATOR/reference"))
import kt_python_2d_core as kt

STEPS = (8, 16, 32, 64)
SPATIAL_STEPS = (16, 32, 64, 128)
FRICTION = 0.5
RHO_L, CP_L = 1000.0, 4200.0
RHO_LAVA, CP_LAVA = 2600.0, 1150.0
H_LAVA, T_LAVA, NU_REF, VISC_PAR = 0.1, 1200.0, 1.e-4, 0.002
AMBIENT, GAS_CP, GAS_R, PRESSURE = 300.0, 998.0, 287.051, 101300.0
RHO_G = PRESSURE / (GAS_R * AMBIENT)
SOLID_RHO, DIAM, KIN_VISC, GRAV = 2000.0, 2.e-4, 1.48e-5, 9.81
CHEZY = 2.0
COOLING = RHO_LAVA * H_LAVA * CP_LAVA / 32.0
ORDER_MIN, ORDER_MAX = 0.8, 1.2
EXACT_LIMIT = 2.e-10
# The production Newton residual tolerances are 1e-5, not roundoff.
# Allow their accumulated trajectory contribution in the discrete-map test.
NEWTON_MAP_LIMIT = 5.e-5
BUDGET_LIMIT = 5.e-10
SPLIT_MAP_LIMIT = 2.e-8
STEP_RE = re.compile(
    r"TIMESTEP_DIAG step=\s*(\d+)\s+t=\s*(\S+)\s+cfl_dt=\s*(\S+)"
    r"\s+accepted_dt=\s*(\S+)"
)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def namelist(name, lines):
    return "&" + name + "\n " + ",\n ".join(lines) + ",\n /\n"


def rheology_lines(prefix, model, method="EXPLICIT", group=1):
    values = [f"{prefix}%RHEOLOGY_MODEL='{model}'",
              f"{prefix}%RHEOLOGY_METHOD='{method}'",
              f"{prefix}%RHEOLOGY_GROUP={group}"]
    if model == "quadratic":
        values.append(f"{prefix}%FRICTION_FACTOR={FRICTION}")
    elif model == "lava":
        values.extend([f"{prefix}%NU_REF={NU_REF}", f"{prefix}%VISC_PAR={VISC_PAR}",
                       f"{prefix}%T_REF={T_LAVA}", f"{prefix}%TAU0=0.0"])
    return values


def thermal_lines(prefix, cooling, method, group):
    if not cooling:
        return [f"{prefix}%THERMAL_COOLING_FLAG=F"]
    return [f"{prefix}%THERMAL_COOLING_FLAG=T", f"{prefix}%THERMAL_METHOD='{method}'",
            f"{prefix}%THERMAL_GROUP={group}", f"{prefix}%EMISSIVITY=0.0",
            f"{prefix}%ATM_HEAT_TRANSF_COEFF={COOLING}", f"{prefix}%EXP_AREA_FRACT=1.0",
            f"{prefix}%C_P={CP_LAVA}", f"{prefix}%BASAL_CONDUCTION_FLAG=F"]


def mass_lines(prefix):
    return [f"{prefix}%DEPOSITION%SETTLING_FLAG=F",
            f"{prefix}%DEPOSITION%COLLECTIVE_SETTLING_FLAG=F",
            f"{prefix}%EROSION%COEFFICIENT=0.0", f"{prefix}%ENTRAINMENT%FLAG=F",
            f"{prefix}%CARRIER_LIQUID_LOSS%LOSS_RATE=0.0",
            f"{prefix}%LAVA_DEPOSITION%FLAG=F", f"{prefix}%METHOD='EXPLICIT'",
            f"{prefix}%GROUP=4"]


def prepare(directory, initial, duration, count, model, method, group,
            cooling=False, thermal_method="NEWTON", thermal_group=2,
            spacing=1.0, vertices=None, flags=(False, False), limiter=3, materials=None):
    """Write a flat, uniform-profile conservative initialization.

    Shape is (layer,y,x,component); the point grid suppresses spatial transport
    without changing the registered physical sources.
    """
    directory.mkdir(parents=True)
    layers, ny, nx, nv = initial.shape
    gas = layers == 2 or (materials is not None and materials["gas"])
    lava = model == "lava"
    additional_gases = 0 if materials is None else len(materials["gas_constants"])
    solids = nv - 4 - additional_gases
    dx, dy = (spacing if nx > 1 else 1.0), (spacing if ny > 1 else 1.0)
    dt = duration / count
    text = namelist("RUN_PARAMETERS", [
        'RUN_NAME="lie_order"', "OUTPUT_OVERWRITE=T", "RESTART=T", "T_START=0.0",
        f"T_END={duration}", f"DT_OUTPUT={duration}", "OUTPUT_CONS_FLAG=T",
        "OUTPUT_ESRI_FLAG=F", "OUTPUT_NETCDF_FLAG=F", "OUTPUT_RUNOUT_FLAG=F",
        "VERBOSE_LEVEL=0", "SERIAL_FLAG=F"])
    text += namelist("NEWRUN_PARAMETERS", [
        "X0=0.0", "Y0=0.0", f"COMP_CELLS_X={nx}", f"COMP_CELLS_Y={ny}", f"CELL_SIZE={spacing:.17g}",
        f"N_SOLID={solids}", f"N_ADD_GAS={additional_gases}", f"N_LAYERS={layers}",
        f"RHEOLOGY_FLAG={'T' if model != 'none' else 'F'}",
        f"GAS_FLAG={'T' if gas else 'F'}", f"LIQUID_FLAG={'F' if gas or lava else 'T'}",
        f"LAVA_FLAG={'T' if lava else 'F'}", "RADIAL_SOURCE_FLAG=F", "LATERAL_SOURCE_FLAG=F",
        "BOTTOM_RADIAL_SOURCE_FLAG=F", "BOTTOM_FISSURAL_SOURCE_FLAG=F",
        "COLLAPSING_VOLUME_FLAG=F", "SUBTRACT_INIT_FLAG=F",
        f"SLOPE_CORRECTION_FLAG={'T' if flags[0] else 'F'}",
        f"CURVATURE_TERM_FLAG={'T' if flags[1] else 'F'}",
        "STOCHASTIC_FLAG=F", "PORE_PRESSURE_FLAG=F"])
    text += namelist("SUBSTRATE_PARAMETERS", [
        'SUBSTRATE%TOPOGRAPHY_FILE="topography_dem.asc"', "SUBSTRATE%TOPO_CHANGE_FLAG=F"])
    x, y = np.meshgrid((np.arange(nx) + 0.5)*dx, (np.arange(ny) + 0.5)*dy)
    for layer in range(layers):
        # read_solution parses the four characters before .q_2d as the
        # snapshot index; both layers must start from the same index.
        filename = f"initial_L{layer+1}_0000.q_2d"
        with (directory / filename).open("w") as stream:
            for k in range(ny):
                row = np.column_stack((x[k], y[k], initial[layer, k]))
                np.savetxt(stream, row, fmt="%20.12E", delimiter="")
                stream.write(" \n")
        suffix = "_L2" if layer == 1 else ""
        restart = "RESTART_PARAMETERS" if layers == 1 else f"RESTART_L{layer+1}_PARAMETERS"
        text += namelist(restart, [f"N_RESTART_FILES{suffix}=1",
                                   f'RESTART_FILES{suffix}="{filename}"',
                                   f"RELEASE_TIME{suffix}=0.0"])
        slot = "" if layers == 1 else f"_L{layer+1}"
        for side, letter in (("WEST", "W"), ("EAST", "E"), ("SOUTH", "S"), ("NORTH", "N")):
            components = [f"{name}_BC{letter}" for name in ("H", "HU", "HV", "T")]
            components += [f"XS_BC{letter}({i+1})" for i in range(solids)]
            components += [f"XG_BC{letter}({i+1})" for i in range(additional_gases)]
            bc = [setting for component in components for setting in
                  (f"{component}%FLAG=1", f"{component}%VALUE=0.0")]
            text += namelist(f"{side}{slot}_BOUNDARY_CONDITIONS", bc)
        text += namelist(f"RHEOLOGY{slot}_PARAMETERS",
                         rheology_lines("RHEOLOGY" + slot, model, method, group))
        text += namelist(f"TEMPERATURE{slot}_PARAMETERS",
                         thermal_lines("THERMAL" + slot, cooling, thermal_method, thermal_group))
        text += namelist(f"MASS_EXCHANGE{slot}_PARAMETERS", mass_lines("MASS_EXCHANGE" + slot))
    text += namelist("NUMERIC_PARAMETERS", [
        "KT_TRACE_RECONSTRUCTION='froude_blend'", f"DT0={dt:.17g}", f"MAX_DT={dt:.17g}",
        "CFL=0.24", f"LIMITER={nv}*{limiter}", "THETA=1.3", "RECONSTR_COEFF=1.0"])
    text += namelist("EXPL_TERMS_PARAMETERS", [
        f"GRAV={GRAV}", "GEOMETRY_CURVATURE_METHOD='EXPLICIT'", "GEOMETRY_CURVATURE_GROUP=0"])
    gas_lines = [f"SP_HEAT_A={GAS_CP}", f"SP_GAS_CONST_A={GAS_R}", f"KIN_VISC_A={KIN_VISC}",
                 f"PRES={PRESSURE}", f"T_AMBIENT={AMBIENT}"]
    if materials is not None:
        gas_lines = [f"SP_HEAT_A={materials['cp_air']}", f"SP_GAS_CONST_A={materials['r_air']}",
                     f"KIN_VISC_A={KIN_VISC}", f"PRES={materials['pressure']}",
                     f"T_AMBIENT={materials['temperature']}"]
        if additional_gases:
            gas_lines += ["SP_HEAT_G=" + ",".join(map(str, materials["gas_cp"])),
                          "SP_GAS_CONST_G=" + ",".join(map(str, materials["gas_constants"]))]
    text += namelist("GAS_TRANSPORT_PARAMETERS", gas_lines)
    if lava:
        text += namelist("LAVA_TRANSPORT_PARAMETERS", [f"SP_HEAT_L={CP_LAVA}", f"RHO_L={RHO_LAVA}"])
    elif not gas:
        text += namelist("LIQUID_TRANSPORT_PARAMETERS", [
            f"SP_HEAT_L={CP_L if materials is None else materials['cp_liquid']}",
            f"RHO_L={RHO_L}", "KIN_VISC_L=1.e-6"])
    if solids:
        solid_lines = [f"RHO_S={SOLID_RHO}", f"DIAM_S={DIAM}", f"SP_HEAT_S={GAS_CP}"]
        if materials is not None:
            solid_lines = ["RHO_S=" + ",".join(map(str, materials["solid_density"])),
                           f"DIAM_S={solids}*{DIAM}",
                           "SP_HEAT_S=" + ",".join(map(str, materials["solid_cp"]))]
        text += namelist("SOLID_TRANSPORT_PARAMETERS", solid_lines + ["MAXIMUM_SOLID_PACKING=0.64"])
    if layers == 2:
        text += namelist("INTERLAYER_PARAMETERS", [
            "INTERLAYER_MASS_EXCHANGE%SETTLING_FLAG=T",
            "INTERLAYER_MASS_EXCHANGE%ELUTRIATION_FLAG=F",
            "INTERLAYER_MASS_EXCHANGE%SETTLING_VELOCITY_WEIGHT=1.0",
            "INTERLAYER_MASS_EXCHANGE%METHOD='EXPLICIT'", "INTERLAYER_MASS_EXCHANGE%GROUP=4",
            "INTERLAYER_MOMENTUM_EXCHANGE%MODEL='CHEZY'",
            f"INTERLAYER_MOMENTUM_EXCHANGE%CHEZY_DRAG_COEFF={CHEZY}",
            "INTERLAYER_MOMENTUM_EXCHANGE%METHOD='ANALYTIC'",
            "INTERLAYER_MOMENTUM_EXCHANGE%GROUP=5"])
    (directory / "IMEX_SfloW2D.inp").write_text(text)
    header = (f"ncols {nx+2}\nnrows {ny+2}\nxllcorner -1\nyllcorner -1\n"
              "cellsize 1\nNODATA_value -9999\n")
    dem = np.ones((ny+2, nx+2))
    if vertices is not None:
        require(vertices.shape == (ny+1, nx+1), "invalid Q1 vertex grid")
        require(np.all(vertices >= 0), "negative DEM is clipped by production input")
        # A DEM pixel centre coincides with each computational vertex.
        # The inactive direction is constant, with one DEM row/column.
        dem = np.pad(vertices, 1, mode="edge")
        xll = yll = -1.5*spacing
        if ny == 1:
            require(np.array_equal(vertices[0], vertices[1]), "nonconstant collapsed y bed")
            dem = dem[1:2, :]
            yll = -0.5*spacing
        if nx == 1:
            require(np.array_equal(vertices[:, 0], vertices[:, 1]), "nonconstant collapsed x bed")
            dem = dem[:, 1:2]
            xll = -0.5*spacing
        header = (f"ncols {dem.shape[1]}\nnrows {dem.shape[0]}\n"
                  f"xllcorner {xll:.17g}\nyllcorner {yll:.17g}\n"
                  f"cellsize {spacing:.17g}\nNODATA_value -9999\n")
    np.savetxt(directory / "topography_dem.asc", np.flipud(dem),
               header=header, comments="", fmt="%.16e" if vertices is not None else "%.12e")


def read_state(directory, shape, index, allow_dry=False):
    layers, ny, nx, nv = shape
    result = np.empty(shape)
    for layer in range(layers):
        slot = "" if layers == 1 else f"_L{layer+1}"
        files = list((directory / "OUTPUT/lie_order/snapshots").glob(
            f"*/lie_order{slot}_{index:04d}.q_2d"))
        require(len(files) == 1, f"{directory}: missing or duplicate snapshot {index}, layer {layer+1}")
        data = np.loadtxt(files[0], ndmin=2)
        require(data.shape == (ny*nx, nv+2), f"{directory}: unexpected output shape {data.shape}")
        result[layer] = data[:, 2:].reshape(ny, nx, nv)
    mass = result[..., 0]
    require(np.isfinite(result).all() and np.all(mass >= 0 if allow_dry else mass > 0),
            f"{directory}: nonfinite or inadmissible mass")
    return result


def run(solver, root, name, initial, duration, count, threads=1,
        allow_dry=False, adaptive=False, **settings):
    directory = root / name / f"{count:04d}-threads-{threads}"
    prepare(directory, initial, duration, count, **settings)
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
               OPENBLAS_NUM_THREADS="1", IMEX_TIMESTEP_DIAGNOSTICS="all")
    with (directory / "solver.log").open("w") as stream:
        completed = subprocess.run([str(solver)], cwd=directory, env=env,
                                   stdout=stream, stderr=subprocess.STDOUT, timeout=120)
    log = (directory / "solver.log").read_text()
    require(completed.returncode == 0, f"{directory}: solver failed\n{log[-10000:]}")
    team = re.search(r"Parallel run:\s*number of threads used\s+(\d+)", log)
    require(team is not None and int(team.group(1)) == threads,
            f"{directory}: wrong solver-reported OpenMP thread count")
    rows = np.array([[float(value) for value in match] for match in STEP_RE.findall(log)])
    dt = duration / count
    if adaptive:
        require(rows.ndim == 2 and rows.shape[1] == 4 and len(rows) >= count,
                f"{directory}: missing accepted time history")
        require(np.all(np.isfinite(rows)) and np.all(rows[:, 3] > 0)
                and np.all(rows[:, 3] <= dt + 1.e-12)
                and np.all(rows[:, 3] <= rows[:, 2] + 1.e-12),
                f"{directory}: invalid accepted step or CFL violation")
        require(np.allclose(rows[:, 1], np.r_[0., np.cumsum(rows[:-1, 3])], rtol=0, atol=1.e-12)
                and abs(np.sum(rows[:, 3])-duration) <= 1.e-12,
                f"{directory}: incomplete time history")
    else:
        require(rows.shape == (count, 4), f"{directory}: incorrect accepted step count")
        require(np.allclose(rows[:, 1], np.arange(count)*dt, rtol=0, atol=1.e-12)
                and np.allclose(rows[:, 3], dt, rtol=0, atol=1.e-12),
                f"{directory}: requested fixed-step trajectory not executed")
    require(np.array_equal(rows[:, 0], np.arange(1, len(rows)+1)), f"{directory}: step indices")
    np.save(directory / "accepted_steps.npy", rows)
    before = read_state(directory, initial.shape, 0, allow_dry=allow_dry)
    # Python input has 13 significant digits, Fortran E20.12 output has 12.
    # The worst relative round-trip quantization is 5.5e-12; this check
    # concerns text serialization only, not the numerical acceptance gates.
    require(np.allclose(before, initial, rtol=6.e-12, atol=2.e-12),
            f"{directory}: initialized conservative state differs from fixture")
    return read_state(directory, initial.shape, 1, allow_dry=allow_dry)


def scaled_error(actual, reference, scale):
    return float(np.max(np.abs(actual-reference) / scale))


def convergence(name, errors, records):
    errors = np.asarray(errors)
    require(np.all(np.isfinite(errors)) and np.all(errors > 0),
            f"{name}: invalid convergence errors {errors}")
    orders = np.log2(errors[:-1] / errors[1:])
    record = dict(case=name, errors=errors.tolist(), orders=orders.tolist())
    records.append(record)
    print("LIE_CONVERGENCE " + json.dumps(record), flush=True)
    require(np.all(orders > 0) and np.all(orders[-2:] >= ORDER_MIN)
            and np.all(orders[-2:] <= ORDER_MAX),
            f"{name}: expected asymptotic first order, obtained {orders}")


def independent_reference(rhs, initial, duration, scale):
    """Integrate the unsplit ODE in normalized conservative coordinates.

    Two tolerances provide an independent reference accuracy estimate.
    """
    shape = initial.shape
    scale = np.broadcast_to(scale, shape)
    normalized = (initial / scale).ravel()

    def derivative(t, z):
        return (rhs((z.reshape(shape)*scale)) / scale).ravel()

    values = []
    for rtol in (2.e-10, 2.e-12):
        sol = solve_ivp(derivative, (0.0, duration), normalized, method="DOP853",
                        rtol=rtol, atol=rtol*0.01, t_eval=[duration])
        require(sol.success and sol.y.shape == (normalized.size, 1),
                "independent ODE reference failed: " + sol.message)
        value = sol.y[:, -1].reshape(shape)*scale
        require(np.isfinite(value).all(), "nonfinite independent reference")
        values.append(value)
    return values[-1], scaled_error(values[0], values[1], scale)


def point(rho, cp, depth, temperature, velocity):
    mass = rho * depth
    return np.array([mass, mass*velocity[0], mass*velocity[1],
                     mass*cp*temperature]).reshape(1, 1, 1, 4)


def check_column_invariants(actual, initial, thermal=False):
    require(scaled_error(actual[..., 0], initial[..., 0], initial[..., 0]) <= BUDGET_LIMIT,
            "source-only column changed mass")
    if not thermal:
        require(scaled_error(actual[..., 3], initial[..., 3], initial[..., 3]) <= BUDGET_LIMIT,
                "momentum source changed sensible energy")


def quadratic_cases(solver, root, records):
    initial = point(RHO_L, CP_L, 1.0, AMBIENT, (1.5, 0.5))
    duration = 2.0
    mass = initial[0, 0, 0, 0]
    velocity = initial[0, 0, 0, 1:3]/mass
    speed = np.linalg.norm(velocity)
    exact = velocity/(1+FRICTION*speed*duration)
    for method in ("EXPLICIT", "NEWTON", "ANALYTIC"):
        name = "quadratic-" + method.lower()
        errors = []
        for count in STEPS:
            actual = run(solver, root, name, initial, duration, count,
                         model="quadratic", method=method, group=1)
            check_column_invariants(actual, initial)
            v = actual[0, 0, 0, 1:3]/mass
            error = scaled_error(v, exact, speed)
            errors.append(error)
            # Independent finite-step recurrence detects a wrong method even
            # when both explicit and implicit paths converge at first order.
            s = speed
            dt = duration/count
            for _ in range(count):
                if method == "EXPLICIT":
                    s -= dt*FRICTION*s*s
                elif method == "NEWTON":
                    s = 2*s/(1+math.sqrt(1+4*dt*FRICTION*s))
                else:
                    s /= 1+dt*FRICTION*s
            map_limit = NEWTON_MAP_LIMIT if method == "NEWTON" else EXACT_LIMIT
            require(scaled_error(v, velocity*s/speed, speed) <= map_limit,
                    f"{name}/{count}: discrete source map mismatch")
        if method == "ANALYTIC":
            records.append(dict(case=name, errors=errors, exact_limit=EXACT_LIMIT))
            require(max(errors) <= EXACT_LIMIT, f"{name}: exact trajectory mismatch")
            print("PASS exact analytic quadratic trajectory", flush=True)
        else:
            convergence(name, errors, records)


def coupled_thermal_cases(solver, root, records):
    initial = point(RHO_LAVA, CP_LAVA, H_LAVA, T_LAVA, (1.0, 0.5))
    q0 = initial[0, 0, 0].copy()
    duration = 16.0
    mass, capacity = q0[0], q0[0]*CP_LAVA
    scale = np.maximum(1.0, np.abs(q0))

    def rhs(q):
        temperature = q[3]/capacity
        rate = 3*NU_REF/H_LAVA**2 * np.exp(-VISC_PAR*(temperature-T_LAVA))
        return np.array([0.0, -rate*q[1], -rate*q[2], -COOLING*(temperature-AMBIENT)])

    reference, uncertainty = independent_reference(rhs, q0, duration, scale)
    for name, method, thermal_group in (("coupled-newton", "NEWTON", 1),
                                        ("split-analytic", "ANALYTIC", 2)):
        errors = []
        for count in STEPS:
            actual = run(solver, root, name, initial, duration, count, model="lava",
                         method=method, group=1, cooling=True, thermal_method=method,
                         thermal_group=thermal_group)
            check_column_invariants(actual, initial, thermal=True)
            q = actual[0, 0, 0]
            temperature = q[3]/capacity
            require(AMBIENT < temperature < T_LAVA, f"{name}: invalid cooling")
            require(np.linalg.norm(q[1:3]) < np.linalg.norm(q0[1:3]), f"{name}: drag not exercised")
            # Verify the exact per-method recurrence separately from the
            # unsplit ODE. Both laws are linear when the other state is frozen.
            dt = duration/count
            t = T_LAVA
            momentum = q0[1:3].copy()
            for _ in range(count):
                if method == "NEWTON":
                    t = AMBIENT + (t-AMBIENT)/(1+dt*COOLING/capacity)
                    rate = 3*NU_REF/H_LAVA**2*math.exp(-VISC_PAR*(t-T_LAVA))
                    momentum /= 1+dt*rate
                else:
                    rate = 3*NU_REF/H_LAVA**2*math.exp(-VISC_PAR*(t-T_LAVA))
                    momentum *= math.exp(-dt*rate)
                    t = AMBIENT+(t-AMBIENT)*math.exp(-dt*COOLING/capacity)
            expected = np.array([mass, *momentum, capacity*t])
            map_limit = NEWTON_MAP_LIMIT if method == "NEWTON" else EXACT_LIMIT
            require(scaled_error(q, expected, scale) <= map_limit,
                    f"{name}/{count}: wrong grouped discrete map")
            errors.append(scaled_error(q, reference, scale))
        require(uncertainty < 0.01*errors[-1], f"{name}: reference accuracy insufficient")
        convergence(name, errors, records)
        records[-1]["reference_uncertainty"] = uncertainty


def spatial_cases(solver, root, records):
    nx = ny = 12
    x, y = np.meshgrid(np.arange(nx)+0.5, np.arange(ny)+0.5)
    bump = np.maximum(0.0, 1-((x-6)**2+(y-6)**2)/9)**2
    h = 1+0.12*bump
    q0 = np.zeros((ny, nx, 4))
    q0[..., 0] = RHO_L*h
    q0[..., 1] = q0[..., 0]*0.4*bump
    q0[..., 2] = q0[..., 0]*0.2*bump
    # The independent KT reference stores solid mass in component 4.
    # The production fixture instead stores sensible energy there.
    initial = q0[None, ...].copy()
    initial[..., 3] = initial[..., 0]*CP_L*AMBIENT
    vertices = np.ones((ny+1, nx+1))
    params = kt.Parameters(rho_c=RHO_L, rho_a=RHO_G, g=GRAV,
                           eps_sing=1.e-10, reconstruction="froude_blend")
    duration = 0.5
    scale = np.full((1, 1, 4), RHO_L)

    def source(q):
        v = q[..., 1:3]/q[..., 0, None]
        out = np.zeros_like(q)
        out[..., 1:3] = -RHO_L*FRICTION*np.linalg.norm(v, axis=-1)[..., None]*v
        return out

    def rhs(q):
        return kt.rhs(q, vertices, 1.0, 1.0, params) + source(q)

    reference, uncertainty = independent_reference(rhs, q0, duration, scale)
    maps = {}
    for group in (0, 1):
        name = f"spatial-explicit-group-{group}"
        errors = []
        for count in SPATIAL_STEPS:
            actual = run(solver, root, name, initial, duration, count,
                         model="quadratic", method="EXPLICIT", group=group)
            q = actual[0].copy()
            require(scaled_error(q[..., 3], q[..., 0]*CP_L*AMBIENT,
                                 q[..., 0]*CP_L*AMBIENT) <= BUDGET_LIMIT,
                    f"{name}: isothermal transport lost energy consistency")
            q[..., 3] = 0.0
            errors.append(scaled_error(q, reference, scale))
            # Check the ordering of the actual spatial/source transaction
            # against the independent discretization, not just its order.
            predicted = q0.copy()
            dt = duration/count
            for _ in range(count):
                spatial = predicted + dt*kt.rhs(predicted, vertices, 1.0, 1.0, params)
                predicted = spatial + dt*source(predicted if group == 0 else spatial)
            require(scaled_error(q, predicted, scale) <= SPLIT_MAP_LIMIT,
                    f"{name}/{count}: spatial/source map differs")
            if count == SPATIAL_STEPS[0]:
                maps[group] = q.copy()
                if group == 0:
                    parallel = run(solver, root, name, initial, duration, count, threads=4,
                                   model="quadratic", method="EXPLICIT", group=group)
                    require(np.array_equal(parallel, actual), f"{name}: 1/4-thread field mismatch")
        require(uncertainty < 0.01*errors[-1], f"{name}: reference accuracy insufficient")
        convergence(name, errors, records)
        records[-1]["reference_uncertainty"] = uncertainty
    require(scaled_error(maps[0], maps[1], scale) > 10*SPLIT_MAP_LIMIT,
            "spatial fixture does not distinguish group zero from positive-group splitting")


def settling_terminal_speed():
    """Independent bisection of the Schiller-Naumann force balance."""
    target = (4/3)*(SOLID_RHO/RHO_G-1)*DIAM*GRAV*(DIAM/KIN_VISC)**2
    lo, hi = 0.0, 1000.0
    require(target < 24*hi*(1+0.15*hi**0.687), "fixture outside low-Re branch")
    for _ in range(80):
        mid = (lo+hi)/2
        if 24*mid*(1+0.15*mid**0.687) > target:
            hi = mid
        else:
            lo = mid
    return (lo+hi)/2*KIN_VISC/DIAM


def two_layer_case(solver, root, records):
    q0 = np.zeros((2, 5))
    for layer, (depth, alpha, velocity) in enumerate(
            ((1.0, 0.2, (0.5, -0.2)), (2.0, 0.03, (3.0, 1.0)))):
        solid = depth*alpha*SOLID_RHO
        mass = solid + depth*(1-alpha)*RHO_G
        q0[layer] = [mass, mass*velocity[0], mass*velocity[1],
                     mass*GAS_CP*AMBIENT, solid]
    initial = q0[:, None, None, :]
    duration = 2.0
    scale = np.maximum(1.0, np.abs(q0))
    terminal = settling_terminal_speed()

    def rhs(q):
        mass = q[:, 0]
        solid = q[:, 4]
        carrier = mass-solid
        depth = solid/SOLID_RHO + carrier/RHO_G
        alpha = solid/(SOLID_RHO*depth)
        require(np.all(alpha < 0.6) and np.all(alpha > 0)
                and np.all(depth > 1.e-3), "reference left smooth no-packing regime")
        u = q[:, 1:3]/mass[:, None]
        # With equal constituent heat capacities and equal initial temperature,
        # settling transports solid sensible energy at the fixed donor temperature.
        # The lower layer has ample packing capacity; no gas need be transferred.
        settle = SOLID_RHO*alpha[1]*terminal*(1-alpha[1]/0.6)**4.65
        slip = u[1]-u[0]
        drag = CHEZY*(mass[1]/depth[1])*np.linalg.norm(slip)*slip
        transfer = np.array([settle, *(settle*u[1]+drag),
                             settle*GAS_CP*AMBIENT, settle])
        return np.stack((transfer, -transfer))

    reference, uncertainty = independent_reference(rhs, q0, duration, scale)
    errors = []
    for count in STEPS:
        settings = dict(model="none", method="EXPLICIT", group=1)
        actual = run(solver, root, "two-layer-settling-drag", initial, duration, count, **settings)
        q = actual[:, 0, 0]
        # All pair-wide conservative inventories, including both momenta,
        # are conserved. Individual carrier masses must remain unchanged.
        total_scale = np.maximum(1.0, np.sum(np.abs(q0), axis=0))
        require(scaled_error(q.sum(axis=0), q0.sum(axis=0), total_scale) <= BUDGET_LIMIT,
                "two-layer conservative pair budget")
        carrier = q[:, 0]-q[:, 4]
        initial_carrier = q0[:, 0]-q0[:, 4]
        # Carrier mass is a difference of two much larger independently
        # rounded ASCII values. E20.12 has twelve significant digits;
        # the Python initial input has thirteen. Account only for that
        # quantization, in addition to the predeclared physical budget.
        final_roundoff = 0.5*np.sum(10.0**(np.floor(np.log10(q[:, [0, 4]]))-11), axis=1)
        initial_roundoff = 0.5*np.sum(10.0**(np.floor(np.log10(q0[:, [0, 4]]))-12), axis=1)
        require(np.all(np.abs(carrier-initial_carrier) <=
                       BUDGET_LIMIT*initial_carrier+final_roundoff+initial_roundoff),
                "unexpected carrier transfer in slack-packing fixture")
        require(np.all(q[:, 4] > 0) and q[1, 4] < q0[1, 4], "settling not exercised")
        require(np.all(carrier > 0), "inadmissible paired carrier inventory")
        depth = q[:, 4]/SOLID_RHO + carrier/RHO_G
        require(np.all(q[:, 4]/(SOLID_RHO*depth) < 0.6),
                "paired trajectory left the prescribed slack-packing regime")
        require(scaled_error(q[:, 3], q[:, 0]*GAS_CP*AMBIENT,
                             q[:, 0]*GAS_CP*AMBIENT) <= BUDGET_LIMIT,
                "two-layer sensible energy transport inconsistent")
        errors.append(scaled_error(q, reference, scale))
        if count == STEPS[0]:
            parallel = run(solver, root, "two-layer-settling-drag", initial, duration,
                           count, threads=4, **settings)
            require(np.array_equal(parallel, actual), "paired Lie 1/4-thread field mismatch")
    require(uncertainty < 0.01*errors[-1], "two-layer reference accuracy insufficient")
    convergence("two-layer-settling-drag", errors, records)
    records[-1]["reference_uncertainty"] = uncertainty


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    args = parser.parse_args()
    solver, root = args.solver.resolve(), args.workdir.resolve()
    require(solver.is_file() and os.access(solver, os.X_OK), f"not an executable: {solver}")
    root.mkdir(parents=True, exist_ok=True)
    records = []
    try:
        quadratic_cases(solver, root, records)
        coupled_thermal_cases(solver, root, records)
        spatial_cases(solver, root, records)
        two_layer_case(solver, root, records)
    finally:
        (root / "convergence.json").write_text(json.dumps(records, indent=2, allow_nan=False)+"\n")
    print("PASS: fixed Lie temporal convergence matrix", flush=True)


if __name__ == "__main__":
    main()
