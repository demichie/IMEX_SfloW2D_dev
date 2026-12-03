#!/usr/bin/env python3
"""Compare raw, tabulated, discrete and solver Keim column trajectories."""
import argparse
from dataclasses import dataclass
from functools import lru_cache
import json
import math
import os
from pathlib import Path
import re
import shutil

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

import run_validation  # Resolve the canonical example preparation module.
from create_example import prepare
from run_validation import (DRAG_MOMENTUM_TOLERANCE, parameter, profile_energy_moments,
                            read_output_manifest, run_command, snapshot)
from run_spatial_comparison import FAMILIES, prepare_tables
from run_keim_energy_study import (ATTRS, GAS_CONSTANT, PRESSURE, SOLID_DENSITY,
                                  SOLID_LIMIT, evaluate, plt, write_csv)

CELLS = 40
CENTER = CELLS//2
INTERIOR = slice(CENTER-2, CENTER+3)
RESOLUTIONS = (50, 100, 200, 400)
BASAL_MARGIN = 0.95*SOLID_LIMIT
CP = np.array([1617.0, 998.0])


@dataclass(frozen=True)
class Column:
    """Fixed inventories, initial geometric speed and particle properties."""

    label: str
    h: float
    u0: float
    diameter: float  # micrometres
    alpha: float
    t: float
    viscosity_override: float | None = None

    @property
    def rho(self):
        return np.array([SOLID_DENSITY, PRESSURE/(GAS_CONSTANT*self.t)])

    @property
    def partial(self):
        return self.rho*np.array([self.alpha, 1-self.alpha])

    @property
    def density(self):
        return self.partial.sum()

    @property
    def composition(self):
        return self.partial/self.density

    @property
    def mass(self):
        return self.h*self.density

    @property
    def drag(self):
        return self.density*ATTRS["cf"]

    @property
    def tf(self):
        return self.h/(ATTRS["cf"]*self.u0)

    @property
    def viscosity(self):
        # Equivalent constant kinematic viscosity at the fixed isothermal state.
        if self.viscosity_override is not None:
            return self.viscosity_override
        return (ATTRS["muRef_Suth"]*(self.t/ATTRS["Tref_Suth"])**1.5
                *(ATTRS["Tref_Suth"]+ATTRS["S_mu"])/(self.t+ATTRS["S_mu"])/self.rho[-1])


COLUMNS = (
    Column("A_reference", 0.6, 20., 100., 0.0005, 300.),
    Column("B_stratified", 0.3, 20., 500., 0.0005, 900.),
    Column("C_negative_residual", 0.3, 40., 500., 0.001, 900.),
    Column("D_thick_fine", 10., 40., 10., 0.0001, 300.),
    Column("E_vertical_potential", 10., 10., 100., 0.0005, 900.),
)


@lru_cache(maxsize=32768)
def raw(column, u):
    return evaluate(column.h, float(u), column.diameter, column.alpha, column.t,
                    kinematic_viscosity=column.viscosity_override)


def make_fixture(column, directory):
    """Use the same isothermal physical viscosity in the generator and solver."""
    fixture = directory/"keim.nml"
    fixture.write_text(f"""&table
 adaptive=.true.
 family='keim'
 interpolation_tolerance=0.002
 max_axis_nodes=1025
/
&keim_parameters
 h_min={0.4*column.h:.17g}, h_max={1.5*column.h:.17g}, transition_ratio=2
 n_h=0, n_ratio=0, n_t=0
 u_min={0.35*column.u0:.17g}, u_max={1.1*column.u0:.17g}
 t_min={column.t-1:.17g}, t_max={column.t+1:.17g}
 ks={ATTRS["ks"]:.17g}, cf={ATTRS["cf"]:.17g}, kappa={ATTRS["kappa"]:.17g}, beta={ATTRS["beta"]:.17g}
 grav={ATTRS["gravity"]:.17g}, pres={PRESSURE:.17g}, sp_gas_const_a={GAS_CONSTANT:.17g}
 sutherland_flag=.false., kin_visc_c={column.viscosity:.17g}
 n_solid=1, max_solid_volume_fraction={SOLID_LIMIT:.17g}
/
&particles
 rho_s={SOLID_DENSITY:.17g}
 diam_s={column.diameter*1e-6:.17g}
 sp_heat_s={CP[0]:.17g}
/
""", encoding="ascii")
    return fixture


def coordinates(column, u):
    return dict(thickness=column.h, temperature=column.t, speed=float(u))


def speed_knots(column, table, low, high, envelope=False):
    """Breakpoints of the table interpolants at fixed h and temperature."""
    if table is None or column.h<=float(table.attrs["h_min"]):
        return []
    coords = coordinates(column, column.u0)
    names = [table.numerator]
    if envelope:
        names.append(table.upper_numerator)
    return [float(u) for name in names
            for u in table.get(f"{name}_1", coords)/table.axes[table.derived_axis]
            if low < u < high]


def admissible_interval(column, tables):
    """Find a connected safe interval containing U0; never clip an invalid state.

    At fixed h and T the tabulated bounds are piecewise linear in the
    inverse speed. Include every nominal and upper-envelope breakpoint,
    as well as a dense raw-profile scan.
    """
    low = max(float(tab.attrs["speed_min"]) for tab in tables.values())*(1+1e-8)
    high = 1.05*column.u0
    points = np.unique([low, column.u0, high, *np.linspace(low, high, 401),
                        *[u for table in tables.values()
                          for u in speed_knots(column, table, low, high, envelope=True)]])

    def valid(u):
        ref = raw(column, u)
        if ref["status"]!="accepted" or ref["basal_solid_volume_fraction"]>BASAL_MARGIN:
            return False
        for table in tables.values():
            coords = coordinates(column, u)
            try:
                table.check_domain(coords, column.composition, column.rho)
                bound = column.alpha*table.basal_bounds(coords, 1)[0]
            except ValueError:
                return False
            if bound>BASAL_MARGIN:
                return False
        return True

    if not valid(column.u0):
        return None, "initial state outside conservative safety margin"
    if not all(valid(u) for u in points[points>column.u0]):
        return None, "no safe upper inversion bracket"
    lower = column.u0
    for u in points[points<column.u0][::-1]:
        if not valid(u):
            break
        lower = float(u)
    if lower==column.u0:
        return None, "no safe deceleration interval"
    return (lower, high), ""


class TablePath:
    """Exact continuous momentum path of the table interpolant.

    At fixed inventories and temperature, the normalized first moment is
    piecewise affine in settling speed/U. Thus P(U) is piecewise affine in
    U. Verify that property against the existing table reference; integrate
    time and shear transfer exactly within each verified interval.
    """

    def __init__(self, column, family, table, low, high):
        self.column = column
        self.family = family
        self.table = table
        self.s = None
        if table is not None and column.h>=float(table.attrs["h_min"])*float(table.attrs["transition_ratio"]):
            self.s = raw(column, column.u0)["shear_factor"]
        # A computed ratio breakpoint can coincide with a requested speed
        # to roundoff. Keep the requested endpoints and initial speed exact.
        anchors = [low, column.u0, high]
        tolerance = 128*np.finfo(float).eps*high
        knots = []
        for u in sorted(speed_knots(column, table, low, high)):
            if min(abs(u-v) for v in anchors)<=tolerance:
                continue
            if not knots or u-knots[-1]>tolerance:
                knots.append(u)
        self.u = np.array(sorted(anchors+knots))
        self.p = np.array([self.moments(u)[0] for u in self.u])
        self.slopes = np.diff(self.p)/np.diff(self.u)
        if np.any(self.slopes<=0):
            raise AssertionError(f"Nonpositive tabulated momentum tangent: {column.label}/{family}")
        mids = (self.u[:-1]+self.u[1:])/2
        expected = np.array([self.moments(u)[0] for u in mids])
        if not np.allclose(expected, (self.p[:-1]+self.p[1:])/2, rtol=2e-11, atol=2e-11):
            raise AssertionError("Momentum map is not piecewise affine in geometric speed")
        self.clock = np.r_[0., np.cumsum(self.slopes/column.drag*(1/self.u[:-1]-1/self.u[1:]))]
        self.work = np.r_[0., np.cumsum(0.5*self.slopes*np.diff(self.u**2))]
        i0 = int(np.flatnonzero(self.u==column.u0)[0])
        self.p0 = self.p[i0]
        self.clock0 = self.clock[i0]
        self.work0 = self.work[i0]

    def moments(self, u):
        c = self.column
        return profile_energy_moments(self.table, c.h, float(u), c.t,
                                      c.composition, c.rho, CP)

    def momentum(self, u):
        if np.min(u)<self.u[0] or np.max(u)>self.u[-1]:
            raise ValueError("Speed outside preflight momentum bracket")
        return np.interp(u, self.u, self.p)

    def inverse(self, p):
        if np.min(p)<self.p[0] or np.max(p)>self.p[-1]:
            raise ValueError("Momentum outside preflight inversion bracket")
        return np.interp(p, self.p, self.u)

    def continuous_speed(self, t):
        if t==0:
            return self.column.u0
        target = self.clock0-t
        if not 0<=target<=self.clock[-1]:
            raise ValueError("Time outside preflight trajectory")
        i = min(len(self.slopes)-1, max(0, np.searchsorted(self.clock, target, side="right")-1))
        return 1/(1/self.u[i]-self.column.drag*(target-self.clock[i])/self.slopes[i])

    def step(self, p, dt):
        return brentq(lambda u: self.momentum(u)+dt*self.column.drag*u*u-p,
                      self.u[0], float(self.inverse(p)), xtol=1e-12)

    def shear_work(self, u):
        if self.s is None:
            return None
        self.momentum(u)  # Reject out-of-range queries rather than extrapolating.
        return self.s*(self.work0-np.interp(u*u, self.u**2, self.work))


def continuous_raw(column, family, duration):
    """Return the raw-profile continuous speed and shear transfer."""
    initial = raw(column, column.u0)
    if family!="keim":
        def solution(time):
            u = column.u0/(1+time/column.tf)
            work = (None if family=="uniform" else
                    0.5*column.mass*initial["shear_factor"]*(column.u0**2-u*u))
            return u, work
        return solution

    def rhs(_, state):
        u = state[0]
        ref = raw(column, u)
        if ref["status"]!="accepted":
            raise ValueError("Raw reference left its admissible domain")
        return [-column.drag*u*u/(column.mass*ref["momentum_tangent"]),
                column.drag*u**3*ref["shear_factor"]]

    result = solve_ivp(rhs, (0., duration), [column.u0, 0.],
                       rtol=1e-10, atol=[1e-11, 1e-9],
                       max_step=duration/50, dense_output=True)
    if not result.success:
        raise RuntimeError(result.message)
    # Check the final integration against independent quadrature in speed.
    u_end, work_end = result.y[:, -1]
    time_check = quad(lambda u: column.mass*raw(column, u)["momentum_tangent"]
                      /(column.drag*u*u), u_end, column.u0, epsabs=1e-10, epsrel=1e-10)[0]
    work_check = quad(lambda u: column.mass*u*raw(column, u)["momentum_tangent"]
                      *initial["shear_factor"], u_end, column.u0,
                      epsabs=1e-8, epsrel=1e-10)[0]
    if (abs(time_check-duration)>1e-8*max(1., duration)
            or abs(work_check-work_end)>1e-8*max(1., abs(work_end))):
        raise AssertionError("Raw continuous time or shear-work integration mismatch")
    return lambda time: tuple(result.sol(time))


def raw_moments(column, family, u):
    if family=="keim":
        ref = raw(column, u)
        return np.array([column.mass*ref["B1"]*u, ref["kinetic_J_m2"], ref["kinetic_flux_W_m"]])
    ref = raw(column, column.u0)
    a2, a3 = (1., 1.) if family=="uniform" else (ref["A2"], ref["A3"])
    return column.mass*np.array([u, 0.5*a2*u*u, 0.5*a3*u**3])


def diagnostic(column, family, steps, level, time, u, moments, initial, work, table=None):
    """Potential energy and basal concentration use the raw profile at this speed.

    The table does not store a vertical density-height moment. Do not
    label the raw reconstruction a conserved or tabulated solver quantity.
    """
    p, k, flux = moments
    loss = initial[1]-k
    if family=="keim":
        ref = raw(column, u)
        if ref["status"]!="accepted":
            raise ValueError("Diagnostic speed outside raw profile domain")
        potential = ref["vertical_potential_J_m2"]
        potential0 = raw(column, column.u0)["vertical_potential_J_m2"]
        basal = ref["basal_solid_volume_fraction"]
    else:
        potential = potential0 = 0.5*ATTRS["gravity"]*column.mass*column.h
        basal = column.alpha
    bound = None if table is None else column.alpha*table.basal_bounds(coordinates(column, u), 1)[0]
    residual = None if work is None else loss-work
    return dict(case=column.label, family=family, steps=steps, level=level,
                time_s=time, time_over_tf=time/column.tf, speed_m_s=u,
                favre_speed_m_s=p/column.mass, momentum_kg_per_m_s=p,
                kinetic_J_m2=k, kinetic_flux_W_m=flux, kinetic_loss_J_m2=loss,
                shear_transfer_J_m2=work, kinetic_closure_residual_J_m2=residual,
                closure_residual_over_initial_kinetic=None if residual is None else residual/initial[1],
                closure_residual_over_loss=None if residual is None or loss<=0 else residual/loss,
                raw_vertical_potential_J_m2=potential, raw_potential_loss_J_m2=potential0-potential,
                raw_basal_solid_volume_fraction=basal, table_basal_bound=bound)


def run_case(solver, column, family, path, case_dir, table_dir, duration, steps, raw_solution,
             *, raw_moment_map=raw_moments, diagnostic_map=diagnostic):
    """Run the common homogeneous-column solver checks with a supplied raw reference."""
    dt = duration/steps
    prepare(case_dir, family, CELLS, "drag", column.h, steps, homogeneous=True,
            drag_dt=dt, speed=column.u0, temperature=column.t,
            solid_vol_perc=100*column.alpha, diameter=column.diameter*1e-6,
            kin_visc=column.viscosity, west_discharge=column.h*path.p0/column.mass)
    # Verify the generated input against the independently configured reference.
    expected = dict(RHO_S=SOLID_DENSITY, PRES=PRESSURE, SP_GAS_CONST_A=GAS_CONSTANT,
                    SP_HEAT_S=CP[0], SP_HEAT_A=CP[1], T_INIT=column.t, U_INIT=column.u0,
                    SED_VOL_PERC=100*column.alpha, DIAM_S=column.diameter*1e-6,
                    KIN_VISC_A=column.viscosity)
    expected.update({"HU_BCW%FLAG": 0, "HU_BCW%VALUE": column.h*path.p0/column.mass,
                     "H_BCW%FLAG": 0, "HU_BCE%FLAG": 1})
    for key, value in expected.items():
        if not np.isclose(parameter(case_dir, key), value, rtol=1e-12, atol=0):
            raise AssertionError(f"Generated column input differs: {key}")
    if path.table is not None:
        shutil.copyfile(table_dir/f"{family}.nc", case_dir/f"{family}.nc")
    log = run_command([str(solver)], case_dir, "solver.log",
                      env={**os.environ, "IMEX_TIMESTEP_DIAGNOSTICS": "all"})
    records = re.findall(r"^TIMESTEP_DIAG step=(\d+) t=\s*(\S+) cfl_dt=\s*(\S+) accepted_dt=\s*(\S+)",
                         log, re.M)
    indices = [int(record[0]) for record in records]
    starts = np.array([float(record[1]) for record in records])
    accepted_dt = np.array([float(record[3]) for record in records])
    if (indices != list(range(1, steps+1))
            or not np.allclose(accepted_dt, dt, rtol=1e-10, atol=1e-12)
            or not np.allclose(starts, np.arange(steps)*dt, rtol=0, atol=max(1e-10, duration*1e-10))):
        raise AssertionError(f"Expected {steps} fixed accepted steps of {dt:.17g} s for "
                             f"{column.label}/{family}; observed {len(records)} records, "
                             f"indices={indices}, accepted_dt={accepted_dt.tolist()}, "
                             f"starts={starts.tolist()}; see {case_dir/'solver.log'}")
    name = f"bw_drag_{family}"
    manifest = read_output_manifest(case_dir, name)
    times = np.arange(steps+1)*dt
    if [int(row["snapshot_index"]) for row in manifest]!=list(range(steps+1)):
        raise AssertionError("Unexpected column snapshot indices")
    if not np.allclose([float(row["time_seconds"]) for row in manifest], times,
                       rtol=0, atol=max(1e-10, duration*1e-10)):
        raise AssertionError("Unexpected column snapshot times")

    before = np.array([column.mass, path.p0, 0., column.mass*column.t*(CP@column.composition),
                       column.mass*column.composition[0]])
    initial_all = np.asarray(snapshot(case_dir, name, 0, cells=CELLS))[:, 2:]
    initial = initial_all[INTERIOR]
    if not np.allclose(initial_all, before, rtol=1e-8, atol=1e-8):
        raise AssertionError("Initial homogeneous conservative state differs from table reference")
    u_observed0 = float(path.inverse(initial[2, 1]))
    observed_work0 = path.shear_work(u_observed0)
    k_initial = dict(continuous_raw=raw_moment_map(column, family, column.u0),
                     continuous_table=path.moments(column.u0),
                     backward_euler_table=path.moments(column.u0),
                     solver=path.moments(u_observed0))
    p_be = path.p0
    previous = initial[:, 1]
    result = []
    max_residual = 0.
    max_error_p = 0.
    max_error_u = 0.
    max_spread = 0.
    max_boundary_inventory_error = 0.
    # The inlet maintains its initial discharge while the interior decelerates.
    # Only the central five cells represent the isolated homogeneous column.
    # Retain full-domain evidence separately, including on failure.
    inventory_indices = [0, 2, 3, 4]
    labels = ("mass", "transverse_momentum", "thermal_content", "solid_mass")
    for index, time in enumerate(times):
        frame = np.asarray(snapshot(case_dir, name, index, cells=CELLS))
        all_state = frame[:, 2:]
        state = all_state[INTERIOR]
        differences = all_state[:, inventory_indices]-before[inventory_indices]
        scaled = np.abs(differences)/np.maximum(1., np.abs(before[inventory_indices]))
        max_boundary_inventory_error = max(max_boundary_inventory_error,
                                           float(np.max(scaled[np.r_[0:CENTER-2, CENTER+3:CELLS]])))
        with (case_dir/"inventory_diagnostics.csv").open("a", encoding="ascii") as stream:
            if index==0:
                stream.write("step,time_s,cell,x_m,central,"+",".join(labels)+"\\n")
            for j, values in enumerate(differences):
                stream.write(f"{index},{time:.17g},{j+1},{frame[j,0]:.17g},"
                             f"{int(CENTER-2<=j<CENTER+3)},"+
                             ",".join(f"{value:.17g}" for value in values)+"\\n")
        expected_inventory = before[inventory_indices]
        valid = np.isclose(state[:, inventory_indices], expected_inventory, rtol=1e-8, atol=1e-8)
        if not np.all(valid):
            j, k = np.argwhere(~valid)[0]
            raise AssertionError(f"Central homogeneous inventory changed: {column.label}/{family}/"
                                 f"{steps}, step={index}, time={time:.17g}, cell={CENTER-2+j+1}, "
                                 f"x={frame[CENTER-2+j,0]:.17g}, field={labels[k]}, "
                                 f"expected={expected_inventory[k]:.17g}, "
                                 f"actual={state[j,inventory_indices[k]]:.17g}")
        momenta = state[:, 1]
        speeds = path.inverse(momenta)
        if index:
            u_be = path.step(p_be, dt)
            p_be = path.momentum(u_be)
            residual = momenta-previous+dt*column.drag*speeds**2
            max_residual = max(max_residual, float(np.max(np.abs(residual))))
            if np.any(momenta>=previous) or max_residual>DRAG_MOMENTUM_TOLERANCE:
                raise AssertionError(f"Incorrect fixed-step drag residual: {column.label}/{family}/{index}")
            if np.max(np.abs(momenta-p_be))>(index+1)*DRAG_MOMENTUM_TOLERANCE:
                raise AssertionError("Accumulated solver error exceeds drag residual bound")
        else:
            u_be = column.u0
        previous = momenta
        max_error_p = max(max_error_p, float(np.max(np.abs(momenta-p_be))))
        max_error_u = max(max_error_u, float(np.max(np.abs(speeds-u_be))))
        max_spread = max(max_spread, float(np.ptp(momenta)))
        if np.ptp(momenta)>DRAG_MOMENTUM_TOLERANCE:
            raise AssertionError(f"Central column lost spatial homogeneity: {column.label}/{family}/{index}, "
                                 f"spread={np.ptp(momenta):.17g}")
        u_raw, work_raw = raw_solution(time)
        u_cont = path.continuous_speed(time)
        u_solver = float(speeds[2])
        for level, u, moments, work, table in (
                ("continuous_raw", u_raw, raw_moment_map(column, family, u_raw), work_raw, None),
                ("continuous_table", u_cont, path.moments(u_cont), path.shear_work(u_cont), path.table),
                ("backward_euler_table", u_be, path.moments(u_be), path.shear_work(u_be), path.table),
                ("solver", u_solver, path.moments(u_solver), path.shear_work(u_solver), path.table)):
            if level=="solver":
                moments[0] = momenta[2]
                if work is not None:
                    work -= observed_work0
            row = diagnostic_map(column, family, steps, level, time, u, moments, k_initial[level], work, table)
            result.append(row)
    last = {row["level"]: row for row in result[-4:]}
    end_u = lambda level: last[level]["speed_m_s"]
    summary = dict(case=column.label, family=family, steps=steps, dt_s=dt, dt_over_tf=dt/column.tf,
                   duration_s=duration, duration_over_tf=duration/column.tf,
                   max_step_momentum_residual=max_residual, max_solver_be_momentum_error=max_error_p,
                   max_solver_be_speed_error=max_error_u, max_spatial_momentum_spread=max_spread,
                   max_outer_scaled_inventory_deviation=max_boundary_inventory_error,
                   be_time_error=abs(end_u("backward_euler_table")-end_u("continuous_table"))/column.u0,
                   solver_time_error=abs(end_u("solver")-end_u("continuous_table"))/column.u0,
                   table_interpolation_error=abs(end_u("continuous_table")-end_u("continuous_raw"))/column.u0,
                   initial_momentum_interpolation_error=(path.p0-k_initial["continuous_raw"][0])/path.p0,
                   raw_final_closure_residual=last["continuous_raw"]["kinetic_closure_residual_J_m2"],
                   table_final_closure_residual=last["continuous_table"]["kinetic_closure_residual_J_m2"],
                   solver_final_closure_residual=last["solver"]["kinetic_closure_residual_J_m2"],
                   solver_final_raw_potential_loss=last["solver"]["raw_potential_loss_J_m2"])
    print(f"PASS: {column.label}/{family}/{steps}: momentum residual={max_residual:.3e}, "
          f"BE time error={summary['be_time_error']:.3e}", flush=True)
    return result, summary


def plots(column, records, summaries, directory):
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
    for family in FAMILIES:
        finest = [r for r in records if r["case"]==column.label and r["family"]==family
                  and r["steps"]==RESOLUTIONS[-1] and r["level"]=="solver"]
        times = [r["time_over_tf"] for r in finest]
        axes[0, 0].plot(times, [r["speed_m_s"]/column.u0 for r in finest], label=family)
        axes[0, 1].plot(times, [r["favre_speed_m_s"]/column.u0 for r in finest], label=family)
        if family!="uniform":
            axes[1, 0].plot(times, [r["closure_residual_over_initial_kinetic"] for r in finest], label=family)
        rows = [r for r in summaries if r["case"]==column.label and r["family"]==family]
        axes[1, 1].loglog([r["dt_over_tf"] for r in rows], [r["be_time_error"] for r in rows],
                          "o-", label=family)
    for ax, ylabel in zip(axes.flat, ("U/U0", "Favre speed/U0", "Kinetic closure residual/K0",
                                      "BE final speed error/U0")):
        ax.set(xlabel="dt/tf" if ax is axes[1, 1] else "t/tf", ylabel=ylabel)
        ax.legend()
        ax.grid(alpha=0.2)
    fig.savefig(directory/f"{column.label}.png", dpi=150)
    plt.close(fig)


def exact_time_grid(target, resolutions=RESOLUTIONS):
    """Round the common duration down to a binary-exact nested time grid.

    Keep 41 significant binary bits in the finest step, leaving enough
    mantissa bits for the nested grids in double precision. This is a
    roundoff-scale adjustment of the requested physical horizon, not a
    relaxation of the fixed-step acceptance test.
    """
    if not math.isfinite(target) or target<=0:
        raise ValueError("Invalid column duration")
    finest = max(resolutions)
    if any(finest % steps for steps in resolutions):
        raise AssertionError("Time resolutions must divide the finest grid")
    fraction, exponent = math.frexp(target/finest)
    tick = math.ldexp(math.floor(math.ldexp(fraction, 41)), exponent-41)
    duration = finest*tick
    if not 0<duration<=target or target-duration>2e-12*target:
        raise AssertionError("Binary time grid differs excessively from requested duration")
    for steps in resolutions:
        dt = duration/steps
        if dt*steps!=duration or float(str(dt))!=dt or float(str(duration))!=duration:
            raise AssertionError("Time grid is not exactly representable")
        time = 0.
        for index in range(1, steps+1):
            time += dt
            if time!=index*dt:
                raise AssertionError("Time grid accumulates roundoff")
        if time!=duration:
            raise AssertionError("Time grid does not reach the common duration")
    return duration


def run(solver, generator, workdir):
    workdir.mkdir(parents=True, exist_ok=False)
    reports = workdir/"reports"
    reports.mkdir()
    records, summaries, cases = [], [], []
    for column in COLUMNS:
        initial = raw(column, column.u0)
        case_info = dict(case=column.label, h_m=column.h, u0_m_s=column.u0,
                         diameter_um=column.diameter, mean_solid_volume_fraction=column.alpha,
                         temperature_K=column.t, kinematic_viscosity_m2_s=column.viscosity,
                         tf_s=column.tf, initial_raw_basal=initial["basal_solid_volume_fraction"])
        cases.append(case_info)
        if initial["status"]!="accepted":
            case_info.update(status="excluded", reason=initial["status"])
            write_csv(reports/"cases.csv", cases)
            continue
        table_dir = workdir/column.label/"tables"
        table_dir.mkdir(parents=True)
        fixture = make_fixture(column, table_dir)
        tables = prepare_tables(generator, table_dir, fixture, column.u0, column.t)
        case_info["initial_table_basal_bound"] = column.alpha*tables["keim"].basal_bounds(
            coordinates(column, column.u0), 1)[0]
        interval, reason = admissible_interval(column, tables)
        if interval is None:
            case_info.update(status="excluded", reason=reason)
            write_csv(reports/"cases.csv", cases)
            print(f"EXCLUDED: {column.label}: {reason}", flush=True)
            continue
        low, high = interval
        paths = {family: TablePath(column, family, tables.get(family), low, high) for family in FAMILIES}
        uniform, control = paths["uniform"], paths["keim_velocity"]
        if (not np.allclose(control.p, column.mass*control.u, rtol=1e-11, atol=1e-11)
                or not np.isclose(uniform.clock0, control.clock0, rtol=1e-10, atol=1e-11)
                or control.moments(column.u0)[1]<uniform.moments(column.u0)[1]):
            raise AssertionError("Velocity-only control failed homogeneous momentum/energy identities")
        raw_limit = quad(lambda u: column.mass*raw(column, u)["momentum_tangent"]
                         /(column.drag*u*u), low, column.u0, epsabs=1e-10, epsrel=1e-10)[0]
        requested_duration = min(column.tf, 0.9*min(raw_limit, *(p.clock0 for p in paths.values())))
        duration = exact_time_grid(requested_duration)
        case_info.update(status="running", safe_lower_speed_m_s=low, safe_upper_speed_m_s=high,
                         requested_duration_s=requested_duration, duration_s=duration,
                         duration_roundoff_s=requested_duration-duration,
                         duration_over_tf=duration/column.tf)
        write_csv(reports/"cases.csv", cases)
        for family in FAMILIES:
            solution = continuous_raw(column, family, duration)
            previous = None
            for steps in RESOLUTIONS:
                case_dir = workdir/column.label/family/str(steps)
                rows, summary = run_case(solver, column, family, paths[family], case_dir,
                                         table_dir, duration, steps, solution)
                if previous is not None:
                    for key in ("be_time_error", "solver_time_error"):
                        old, new = previous[key], summary[key]
                        summary[key+"_order"] = np.log2(old/new) if old>0 and new>0 else None
                    if summary["be_time_error"]>previous["be_time_error"]+1e-10:
                        raise AssertionError("Independent backward-Euler trajectory did not converge")
                previous = summary
                records.extend(rows)
                summaries.append(summary)
                write_csv(reports/"trajectories.csv", records)
                write_csv(reports/"convergence.csv", summaries)
        case_info.update(status="completed")
        write_csv(reports/"cases.csv", cases)
        plots(column, records, summaries, reports)
    if not cases or cases[0]["status"]!="completed":
        raise AssertionError("Mandatory reference column A was not completed")
    metadata = dict(cells=CELLS, central_cells=list(range(CENTER-1, CENTER+4)),
                    resolutions=RESOLUTIONS, basal_safety_limit=BASAL_MARGIN,
                    target_time_over_tf=1., cases_completed=sum(c["status"]=="completed" for c in cases),
                    cases_excluded=sum(c["status"]=="excluded" for c in cases),
                    solver_runs=len(summaries), closure=ATTRS,
                    potential_energy="raw isothermal profile evaluated at each reconstructed speed")
    (reports/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n", encoding="ascii")
    print(json.dumps(metadata, indent=2), flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--generator", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    args = parser.parse_args()
    run(args.solver.resolve(), args.generator.resolve(), args.workdir.resolve())
