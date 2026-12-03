#!/usr/bin/env python3
"""W1 local smooth activation and W2 homogeneous thin-layer trajectories.

Use the established Keim fixture and separate profile/table references.
No dry-state, shock, or blended shear-stress closure is introduced.
"""
import argparse
from functools import lru_cache
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp

from run_validation import activation_weight, check_blended_energy_moments
from run_spatial_comparison import FAMILIES, prepare_tables
from run_keim_column_study import (Column, TablePath, BASAL_MARGIN, coordinates,
                                   speed_knots, exact_time_grid, run_case)
from run_keim_energy_study import write_csv, plt
from keim_spatial_energy import (T, RHO, CP, ATTRS, H_MIN, H_TRANSITION,
                                 thickness_thresholds, raw_attributes, state, balance,
                                 velocity_formula, verify)
from validate_offgrid import FINE_LIMIT, reference, from_table, kinetic_flux_from_table

DEPTHS = (0.05,0.10,0.125,0.15,0.175,0.20,0.25)
SWEEP_DEPTHS = tuple(sorted(set(DEPTHS+(0.099,0.101,0.199,0.201))))
STEPS = (50,100,200)
SPEEDS = (15.,20.,25.)
ALPHAS = (0.0005,0.001)
EPSILONS = (1e-3,1e-4,1e-5)
NAMES = ("B1","B2","B3","Js_over_ms_U","Ja_over_ma_U",
         "bottom_speed_factor","top_speed_factor","bottom_solid_factor","top_solid_factor")


def composition(v):
    _,_,alpha = v
    partial = RHO*np.array([alpha,1-alpha])
    return partial/partial.sum()


def boundary_factors(v,family,table=None,*,unblended=False):
    """Normalized velocity and solid endpoints; no table access below h_min."""
    h,u,alpha = v
    h_min,h_full = thickness_thresholds(table)
    if family=="uniform" or (h<=h_min and not unblended):
        return np.ones(4)
    x = composition(v)
    omega = 1. if unblended else activation_weight(h,h_min,h_full)
    if table is None:
        _,_,ends,ae = reference("keim",raw_attributes(family),h,u,T,x,RHO,CP,activation=omega)
        return np.r_[ends[:,0]/u,ae[:,0]/alpha]
    coords = dict(thickness=h,speed=u,temperature=T)
    _,_,ends,ae = from_table(table,h,u,T,x,RHO,CP,coords)
    factors = np.r_[ends[:,0]/u,ae[:,0]/alpha]
    return 1+omega*(factors-1)


def normalized(v,family,table=None,*,unblended=False):
    """Normalized first three mass moments, constituent fluxes and endpoints."""
    h,u,alpha = v
    masses = h*RHO*np.array([alpha,1-alpha])
    m = masses.sum()
    if not unblended or family=="uniform":
        y = state(v,family,table)
        momentum,k,fk,j = y[2],y[6],y[7],y[3:5]
    else:
        x = masses/m
        coords = dict(thickness=h,speed=u,temperature=T)
        if table is None:
            attrs = raw_attributes(family)
            q,flux,_,_ = reference("keim",attrs,h,u,T,x,RHO,CP)
            fk = reference("keim",attrs,h,u,T,x,RHO,CP,kinetic_flux=True)
        else:
            q,flux,_,_ = from_table(table,h,u,T,x,RHO,CP,coords)
            fk = kinetic_flux_from_table(table,h,u,x,RHO,coords)
        momentum,k,j = q[1],0.5*flux[1],flux[3:]
    return np.r_[momentum/(m*u),2*k/(m*u*u),2*fk/(m*u**3),
                 j/(masses*u),boundary_factors(v,family,table,unblended=unblended)]


def one_sided(v,family,table,eps,*,unblended=False):
    """Second-order one-sided derivatives with respect to h/h_threshold."""
    v = np.asarray(v,dtype=float)
    dh = np.array([eps*v[0],0.,0.])
    f = lambda point: normalized(point,family,table,unblended=unblended)
    f0 = f(v)
    left = (3*f0-4*f(v-dh)+f(v-2*dh))/(2*eps)
    right = (-3*f0+4*f(v+dh)-f(v+2*dh))/(2*eps)
    return left,right


def verify_local(tables,reports):
    """W1: compare actual blended products and distinguish raw-table slope jumps."""
    check_blended_energy_moments()
    for table in tables.values():
        if thickness_thresholds(table)!=(H_MIN,H_TRANSITION):
            raise AssertionError("Unexpected shared thin-layer thresholds")
    rows,derivatives = [],[]
    vx = np.array([0.008,-0.1,1e-5])
    for family,h,u,alpha in product(FAMILIES,SWEEP_DEPTHS,SPEEDS,ALPHAS):
        v = np.array([h,u,alpha])
        table = tables.get(family)
        raw = normalized(v,family)
        tab = normalized(v,family,table)
        error = float(np.max(abs(tab-raw)/np.maximum(1.,abs(raw))))
        for representation,selected,values in (("raw",None,raw),("table",table,tab)):
            b = balance(v,vx,family,selected)
            scale = max(1.,abs(b["drag"]),abs(b["transport"]),abs(b["pressure"]),
                        abs(b["segregation"]))
            row = dict(family=family,representation=representation,h_m=h,u_m_s=u,
                       alpha=alpha,omega=0. if family=="uniform" else
                       activation_weight(h,H_MIN,H_TRANSITION),
                       table_raw_scaled_difference=error,**dict(zip(NAMES,values)),**b)
            rows.append(row)
            write_csv(reports/"local_moments.csv",rows)
            if not np.all(np.isfinite(values)) or error>FINE_LIMIT:
                raise AssertionError(f"Local moment or endpoint accuracy failure: {row}")
            if values[1]<values[0]**2-1e-10 or values[2]*values[0]<values[1]**2-1e-10:
                raise AssertionError("Blended mass-weighted moment inequalities failed")
            if abs(b["identity_error"])>2e-7*scale:
                raise AssertionError(f"Blended chain rule failed: {row}")
            if family=="uniform" or h<=H_MIN:
                if not np.array_equal(state(v,family,selected),state(v,"uniform")):
                    raise AssertionError("Uniform bypass changed the physical state")
                if np.max(abs(values-1))>2e-12 or abs(b["spatial"])>2e-7*scale:
                    raise AssertionError("Uniform-limit moment or energy identity failed")
            if family=="keim_velocity":
                reduced = velocity_formula(v,np.array([vx[0],vx[1],0.]),selected)
                general = balance(v,np.array([vx[0],vx[1],0.]),family,selected)["spatial"]
                if abs(reduced-general)>2e-7*scale:
                    raise AssertionError(f"Blended velocity-only identity failed: {row}")
            if h<H_TRANSITION and b["shear_transfer"] is not None:
                raise AssertionError("Full-profile shear transfer assigned below activation threshold")

    for family,representation,h,u,alpha,eps in product(
            FAMILIES,("raw","table"),(H_MIN,H_TRANSITION),SPEEDS,ALPHAS,EPSILONS):
        table = tables.get(family) if representation=="table" else None
        v = np.array([h,u,alpha])
        left,right = one_sided(v,family,table,eps)
        if h==H_TRANSITION:
            raw_left,raw_right = one_sided(v,family,table,eps,unblended=True)
        else:
            raw_left = raw_right = np.zeros(len(NAMES))
        for i,name in enumerate(NAMES):
            row = dict(family=family,representation=representation,threshold_m=h,
                       u_m_s=u,alpha=alpha,relative_step=eps,quantity=name,
                       derivative_left=left[i],derivative_right=right[i],
                       derivative_jump=right[i]-left[i],
                       underlying_left=raw_left[i],underlying_right=raw_right[i],
                       added_left=left[i]-raw_left[i],added_right=right[i]-raw_right[i])
            derivatives.append(row)
        write_csv(reports/"threshold_derivatives.csv",derivatives)
        # At h_min the derivative of every normalized correction must vanish.
        # At h_tr the activation must add no derivative jump, even when the
        # underlying piecewise-linear table has different slopes at a knot.
        if eps==EPSILONS[-1]:
            if max(np.max(abs(left-raw_left)),np.max(abs(right-raw_right)))>2e-6:
                raise AssertionError(f"Activation derivative mismatch: {family}/{representation}/{v}")
            if representation=="raw" and np.max(abs(right-left))>2e-6:
                raise AssertionError("Theoretical profile derivative is discontinuous at a threshold")

    # The uniform bypass must not consult speed-axis data; above h_min the
    # very same inadmissible speed is rejected, not silently extrapolated.
    for family,table in tables.items():
        for h in (0.05,H_MIN):
            for u in (5.,50.):
                v = [h,u,ALPHAS[0]]
                if not np.array_equal(state(v,family,table),state(v,"uniform")):
                    raise AssertionError("Thin uniform bypass queried a restricted speed")
        for u in (5.,50.):
            try:
                state([0.125,u,ALPHAS[0]],family,table)
            except ValueError:
                pass
            else:
                raise AssertionError("Active profile accepted an out-of-range speed")
    print(f"PASS: W1 {len(rows)} local states and {len(derivatives)} derivative records",flush=True)
    return len(rows),len(derivatives)


@lru_cache(maxsize=32768)
def raw_moments(column,family,u):
    y = state([column.h,float(u),column.alpha],family)
    return y[[2,6,7]]


@lru_cache(maxsize=32768)
def raw_basal(column,family,u):
    return column.alpha*boundary_factors([column.h,float(u),column.alpha],family)[2]


def continuous_raw(column,family,duration,path):
    """Independent blended-profile continuous momentum trajectory.

    Differentiate direct raw quadrature in speed; verify the final time
    independently by integrating P/U^3 after integration by parts.
    """
    shear = path.s
    if family!="keim" or column.h<=H_MIN:
        def solution(time):
            u = column.u0/(1+time/column.tf)
            work = None if shear is None else 0.5*column.mass*shear*(column.u0**2-u*u)
            return u,work
        return solution

    p = lambda u: raw_moments(column,family,float(u))[0]
    def rhs(_,z):
        u = z[0]
        if not path.u[0]<=u<=path.u[-1]:
            raise ValueError("Continuous raw trajectory outside preflight interval")
        du = u*1e-5
        tangent = (p(u+du)-p(u-du))/(2*du)
        if tangent<=0:
            raise AssertionError("Nonpositive blended raw momentum tangent")
        return [-column.drag*u*u/tangent,0. if shear is None else column.drag*u**3*shear]
    result = solve_ivp(rhs,(0.,duration),[column.u0,0.],rtol=1e-10,
                       atol=[1e-11,1e-10],max_step=duration/50,dense_output=True)
    if not result.success:
        raise RuntimeError(result.message)
    ue,work = result.y[:,-1]
    u0 = column.u0
    check_time = (p(u0)/u0**2-p(ue)/ue**2
                  +2*quad(lambda u:p(u)/u**3,ue,u0,epsabs=1e-11,epsrel=1e-10)[0])/column.drag
    if abs(check_time-duration)>1e-8*duration:
        raise AssertionError("Independent blended continuous time integral mismatch")
    if shear is not None:
        check_work = shear*(u0*p(u0)-ue*p(ue)
                            -quad(p,ue,u0,epsabs=1e-10,epsrel=1e-10)[0])
        if abs(check_work-work)>1e-8*max(1.,abs(work)):
            raise AssertionError("Independent full-profile shear integral mismatch")
    def solution(time):
        u,work = result.sol(time)
        return u,None if shear is None else work
    return solution


def diagnostic(column,family,steps,level,time,u,moments,initial,work,table=None):
    """Use actual blended kinetic moments; leave undefined shear/potential empty."""
    p,k,fk = moments
    loss = initial[1]-k
    omega = 0. if family=="uniform" else activation_weight(column.h,H_MIN,H_TRANSITION)
    raw_bottom = raw_basal(column,family,u)
    bound = None
    if table is not None:
        bound = (column.alpha if column.h<=H_MIN else
                 column.alpha*table.basal_bounds(coordinates(column,u),1)[0])
    residual = None if work is None else loss-work
    return dict(case=column.label,h_m=column.h,family=family,steps=steps,level=level,
                omega=omega,time_s=time,time_over_tf=time/column.tf,speed_m_s=u,
                favre_speed_m_s=p/column.mass,momentum_kg_per_m_s=p,
                kinetic_J_m2=k,kinetic_flux_W_m=fk,kinetic_loss_J_m2=loss,
                shear_transfer_J_m2=work,kinetic_closure_residual_J_m2=residual,
                closure_residual_over_initial_kinetic=None if residual is None else residual/initial[1],
                closure_residual_over_loss=None if residual is None or loss<=0 else residual/loss,
                raw_basal_solid_volume_fraction=raw_bottom,table_basal_bound=bound,
                raw_vertical_potential_J_m2=None,raw_potential_loss_J_m2=None)


def preflight(column,tables):
    """Verify the same active-table envelope and raw domain over the speed bracket."""
    low,high = 11.,22.
    points = np.unique([low,column.u0,high,*np.linspace(low,high,101),
                        *[u for table in tables.values()
                          for u in speed_knots(column,table,low,high,envelope=True)]])
    for family in FAMILIES:
        table = tables.get(family)
        for u in points:
            raw_moments(column,family,float(u))
            if column.h>H_MIN and family=="keim":
                basal = column.alpha*boundary_factors(
                    [column.h,u,column.alpha],family,unblended=True)[2]
                if basal>BASAL_MARGIN:
                    raise AssertionError(f"W2 raw basal safety margin exceeded: {column.label}/{u}")
            if column.h>H_MIN and table is not None:
                coords = coordinates(column,u)
                table.check_domain(coords,column.composition,column.rho)
                if column.alpha*table.basal_bounds(coords,1)[0]>BASAL_MARGIN:
                    raise AssertionError(f"W2 conservative basal margin exceeded: {column.label}/{family}/{u}")
            state([column.h,u,column.alpha],family,table)
    paths = {f:TablePath(column,f,tables.get(f),low,high) for f in FAMILIES}
    duration = exact_time_grid(0.5*column.tf,STEPS)
    if min(path.clock0 for path in paths.values())<=duration:
        raise AssertionError("Chosen W2 duration exceeds preflight interval")
    return paths,duration


def run_columns(solver,tables,table_dir,workdir,reports):
    """W2: reuse the validated full solver-column verification machinery."""
    records,summaries = [],[]
    for h in DEPTHS:
        column = Column(f"h_{h:.3f}",h,20.,100.,ALPHAS[0],T,ATTRS["kin_visc_c"])
        paths,duration = preflight(column,tables)
        uniform_trajectories = {}
        for family in FAMILIES:
            path = paths[family]
            if family=="keim_velocity" or h<=H_MIN:
                if not np.allclose(path.p,column.mass*path.u,rtol=1e-11,atol=1e-11):
                    raise AssertionError("Uniform-limit or velocity-only momentum map failed")
            solution = continuous_raw(column,family,duration,path)
            previous = None
            for steps in STEPS:
                case = workdir/column.label/family/str(steps)
                rows,summary = run_case(solver,column,family,path,case,table_dir,duration,steps,solution,
                                        raw_moment_map=raw_moments,diagnostic_map=diagnostic)
                summary.update(h_m=h,omega=0. if family=="uniform" else
                               activation_weight(h,H_MIN,H_TRANSITION))
                fields = ("momentum_kg_per_m_s","speed_m_s","kinetic_J_m2")
                trajectory = np.array([[r[key] for key in fields] for r in rows if r["level"]=="solver"])
                if family=="uniform":
                    uniform_trajectories[steps] = trajectory
                difference = trajectory-uniform_trajectories[steps]
                for i,key in enumerate(fields):
                    summary["max_uniform_difference_"+key] = float(np.max(abs(difference[:,i])))
                    summary["final_uniform_difference_"+key] = float(difference[-1,i])
                if previous is not None:
                    for key in ("be_time_error","solver_time_error"):
                        old,new = previous[key],summary[key]
                        summary[key+"_order"] = np.log2(old/new) if old>0 and new>0 else None
                    if summary["be_time_error"]>previous["be_time_error"]+1e-10:
                        raise AssertionError("Independent thin-column backward Euler did not converge")
                previous = summary
                records.extend(rows)
                summaries.append(summary)
                write_csv(reports/"trajectories.csv",records)
                write_csv(reports/"convergence.csv",summaries)
    finest = [r for r in records if r["steps"]==STEPS[-1] and r["level"]=="solver"
              and np.isclose(r["time_over_tf"],0.5,rtol=0,atol=1e-10)]
    fig,axes = plt.subplots(1,2,figsize=(10,4),layout="constrained")
    for family in FAMILIES:
        selected = sorted((r for r in finest if r["family"]==family),key=lambda r:r["h_m"])
        axes[0].plot([r["h_m"] for r in selected],[r["speed_m_s"]/20 for r in selected],"o-",label=family)
        axes[1].plot([r["h_m"] for r in selected],[r["favre_speed_m_s"]/r["speed_m_s"] for r in selected],
                     "o-",label=family)
    for ax,ylabel in zip(axes,("Final U/U0","Final Favre/geometric speed")):
        ax.axvline(H_MIN,color="gray",linestyle="--")
        ax.axvline(H_TRANSITION,color="gray",linestyle="--")
        ax.set(xlabel="Depth (m)",ylabel=ylabel)
        ax.grid(alpha=0.2)
        ax.legend()
    fig.savefig(reports/"thin_columns.png",dpi=150)
    plt.close(fig)
    expected = len(DEPTHS)*len(FAMILIES)*len(STEPS)
    if len(summaries)!=expected:
        raise AssertionError("Incomplete W2 column study")
    print(f"PASS: W2 {expected} thin-layer trajectories",flush=True)
    return expected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generator",type=Path,required=True)
    parser.add_argument("--solver",type=Path,required=True)
    parser.add_argument("--workdir",type=Path,required=True)
    args = parser.parse_args()
    workdir = args.workdir.resolve()
    workdir.mkdir(parents=True,exist_ok=False)
    reports = workdir/"reports"
    reports.mkdir()
    table_dir = workdir/"tables"
    table_dir.mkdir()
    tables = prepare_tables(args.generator.resolve(),table_dir)
    # Re-run the established full-profile reference before the new thin tests.
    verify(tables,reports)
    local,derivatives = verify_local(tables,reports)
    runs = run_columns(args.solver.resolve(),tables,table_dir,workdir,reports)
    metadata = dict(local_states=local,derivative_records=derivatives,solver_runs=runs,
                    depths=DEPTHS,steps=STEPS,h_min=H_MIN,h_transition=H_TRANSITION,
                    duration_over_tf=0.5,blended_shear_transfer="not defined",
                    vertical_potential="not evaluated in W2")
    (reports/"metadata.json").write_text(json.dumps(metadata,indent=2)+"\n",encoding="ascii")
    print(json.dumps(metadata,indent=2),flush=True)


if __name__=="__main__":
    main()
