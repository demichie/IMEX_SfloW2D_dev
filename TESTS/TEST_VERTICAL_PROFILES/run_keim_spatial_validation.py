#!/usr/bin/env python3
"""Wet Gaussian primitive perturbations: spatial and temporal energy study.

Evaluate the validated smooth identity on reconstructed solver primitives.
The tabulated balance is the numerical consistency diagnostic; the raw
balance at the same primitives is a closure sensitivity, not a second
solver trajectory. Snapshot differentiation and quadrature also contribute
to the reported numerical residual.
"""
import argparse
import csv
import os
from pathlib import Path
import re
import shutil

import numpy as np
from scipy.integrate import cumulative_trapezoid

import run_validation  # Resolve the canonical example preparation module.
from create_example import (DRAG_DEPTH, DRAG_SPEED, DRAG_SOLID_VOL_PERC,
                            SPATIAL_LENGTH, SPATIAL_END, SPATIAL_AMPLITUDE,
                            SPATIAL_WIDTH, prepare)
from run_validation import parameter, run_command
from run_spatial_comparison import FAMILIES, prepare_tables, analyze
from run_keim_column_study import exact_time_grid
from run_keim_energy_study import write_csv, plt
from keim_spatial_energy import T, RHO, CP, CF, G, state, balance

GRIDS = ((200,32), (400,64), (800,128), (1600,256), (800,256), (800,512))
OUTPUT_INTERVALS = 32
EXPERIMENTS = ("S1", "S2", "S3")
VELOCITY_AMPLITUDE = 2.0
CONCENTRATION_AMPLITUDE = 0.0001
DENSE_GRID = (800,512)
DENSE_INTERVALS = 128
DURATION = exact_time_grid(SPATIAL_END, tuple(sorted({steps for _,steps in GRIDS})))
A, B = SPATIAL_LENGTH/4, 3*SPATIAL_LENGTH/4


def initial_primitives(x, experiment):
    """Same background and Gaussian width for all three independent perturbations."""
    if experiment not in EXPERIMENTS:
        raise ValueError("Unknown spatial experiment")
    x = np.asarray(x, dtype=float)
    v = np.tile([DRAG_DEPTH,DRAG_SPEED,DRAG_SOLID_VOL_PERC/100],(x.size,1))
    gaussian = np.exp(-((x-SPATIAL_LENGTH/2)/SPATIAL_WIDTH)**2)
    column,amplitude = {"S1":(0,SPATIAL_AMPLITUDE),"S2":(1,VELOCITY_AMPLITUDE),
                        "S3":(2,CONCENTRATION_AMPLITUDE)}[experiment]
    v[:,column] += amplitude*gaussian
    return v


def write_initial_snapshot(case, cells, experiment, family, table):
    """Use the supported conservative text input, encoded from common primitives.

    Fortran reads whitespace-separated cell records and a blank line after each row.
    The four digits before the extension set the initial output index.
    """
    dx = SPATIAL_LENGTH/cells
    x = (np.arange(cells)+0.5)*dx
    primitives = initial_primitives(x,experiment)
    directory = case/"INITIAL_CONDITIONS"
    path = directory/"initial_0000.q_2d"
    with path.open("w",encoding="ascii") as stream:
        for location,v in zip(x,primitives):
            y = state(v,family,table)
            ms,ma,p = y[:3]
            q = (location,0.5*dx,ms+ma,p,0.,T*(CP[0]*ms+CP[1]*ma),ms)
            stream.write("".join(f"{value:20.12E}" for value in q)+"\n")
        stream.write("\n")
    inp = case/"IMEX_SfloW2D.inp"
    content = inp.read_text(encoding="ascii")
    old = "'INITIAL_CONDITIONS/thickness.asc'"
    if content.count(old)!=1:
        raise AssertionError("Unexpected prepared raster initialization")
    content = content.replace(old,"'INITIAL_CONDITIONS/initial_0000.q_2d'")
    # The raster's constant primitive namelist has no role for a text
    # conservative initial state; do not retain misleading initial values.
    content, count = re.subn(r"(?m)^&INITIAL_PARAMETERS\n[^/]*^/\n", "", content)
    if count!=1:
        raise AssertionError("Expected one raster initial-parameter group")
    inp.write_text(content,encoding="ascii")
    # The conservative file is the only initial state for S2/S3.
    (directory/"thickness.asc").unlink()
    return primitives


def check_steps(log, steps, dt):
    records = re.findall(r"^TIMESTEP_DIAG step=(\d+) t=\s*(\S+) cfl_dt=\s*(\S+) accepted_dt=\s*(\S+)",
                         log, re.M)
    indices = [int(r[0]) for r in records]
    starts = np.array([float(r[1]) for r in records])
    accepted = np.array([float(r[3]) for r in records])
    if (indices!=list(range(1,steps+1))
            or not np.allclose(starts,np.arange(steps)*dt,rtol=0,atol=1e-12)
            or not np.allclose(accepted,dt,rtol=1e-10,atol=1e-12)):
        raise AssertionError(f"Expected {steps} fixed steps of {dt:.17g}; "
                             f"observed {len(records)}, starts={starts.tolist()}, dt={accepted.tolist()}")


def integrate(times, rate):
    return cumulative_trapezoid(rate,times,initial=0.)


def energy_budget(times, dx, fields, boundary_flux):
    """Integral and local residuals from independently reconstructed fields.

    fields columns: E, F_E, drag (signed), R_sp, shear, transport,
    pressure, segregation. Includes temporal and spatial postprocessing error.
    """
    e, f, drag, spatial, shear, transport, pressure, segregation = fields.transpose(2,0,1)
    total = dx*e.sum(axis=1)
    flux = boundary_flux[:,1]-boundary_flux[:,0]
    delta = total-total[0]
    net_flux = integrate(times,flux)
    drag_work = integrate(times,dx*drag.sum(axis=1))
    closure = integrate(times,dx*spatial.sum(axis=1))
    residual = delta+net_flux-drag_work-closure
    # The flux derivative at the first/last central cell uses the same
    # adjacent-cell face interpolation as the regional boundary integral.
    faces = np.column_stack((boundary_flux[:,0],0.5*(f[:,:-1]+f[:,1:]),boundary_flux[:,1]))
    local = np.gradient(e,times,axis=0,edge_order=2)+np.diff(faces,axis=1)/dx-drag-spatial
    abs_local = dx*np.abs(local).sum(axis=1)
    abs_spatial = dx*np.abs(spatial).sum(axis=1)
    result = dict(energy=total, energy_change=delta, net_boundary_energy=net_flux,
                  drag_work=drag_work, spatial_closure=closure, residual=residual,
                  residual_over_initial=residual/total[0],
                  local_residual_l1=abs_local, local_spatial_l1=abs_spatial,
                  cumulative_local_residual_l1=integrate(times,abs_local),
                  cumulative_abs_spatial=integrate(times,abs_spatial),
                  cumulative_transport=integrate(times,dx*transport.sum(axis=1)),
                  cumulative_pressure=integrate(times,dx*pressure.sum(axis=1)),
                  cumulative_segregation=integrate(times,dx*segregation.sum(axis=1)))
    if np.all(np.isfinite(shear)):
        work = integrate(times,dx*shear.sum(axis=1))
        result.update(shear_transfer=work,drag_closure=drag_work+work)
    return result, local


def diagnose(times,data,family,table,central,case):
    """Apply raw and table identities on the same admissible physical states."""
    x = data[0,:,0]
    dx = SPATIAL_LENGTH/len(x)
    indices = np.flatnonzero(central)
    first,last = indices[0],indices[-1]
    if not np.allclose(x,(np.arange(len(x))+0.5)*dx,rtol=0,atol=1e-9):
        raise AssertionError("Unexpected computational cell centers")
    if not (first>0 and last<len(x)-1 and len(indices)*dx==B-A):
        raise AssertionError("Central control volume is not aligned with cell faces")
    if not np.allclose(data[:,:,2],T,rtol=1e-8,atol=1e-8):
        raise AssertionError("Isothermal spatial energy reference is not applicable")
    # Convert the reconstructed solid mass fraction to a volume fraction.
    alpha = data[:,:,3]*data[:,:,4]/(RHO[0]*data[:,:,1])
    v = np.stack((data[:,:,1],data[:,:,6],alpha),axis=-1)
    if np.min(v[:,:,0])<=0.2 or np.min(v[:,:,1])<=0:
        raise AssertionError("Trajectory left the smooth full-profile moving domain")
    grad = np.gradient(v,dx,axis=1,edge_order=2)
    representations = ("table","raw")
    all_fields = {}
    rows = []
    summary = {}
    sampling = []
    stride = (len(times)-1)//OUTPUT_INTERVALS
    if stride<1 or (len(times)-1)!=stride*OUTPUT_INTERVALS:
        raise AssertionError("Incompatible common diagnostic time grid")
    for representation in representations:
        selected = table if representation=="table" else None
        values = np.empty((len(times),len(indices),8))
        faces = np.empty((len(times),2))
        max_identity = 0.
        max_primitive_momentum_error = 0.
        # Constant background states recur on many cells. Cache each exact
        # primitive map and Jacobian within one output frame only.
        for n,time in enumerate(times):
            maps = {}
            balances = {}
            def mapped(j):
                key = tuple(v[n,j])
                if key not in maps:
                    maps[key] = state(v[n,j],family,selected)
                return maps[key]
            for k,j in enumerate(indices):
                y = mapped(j)
                key = (tuple(v[n,j]),tuple(grad[n,j]))
                if key not in balances:
                    balances[key] = balance(v[n,j],grad[n,j],family,selected,mapped=y)
                b = balances[key]
                if not np.isfinite(b["identity_error"]):
                    raise AssertionError("Nonfinite chain-rule identity")
                scale = max(1.,abs(b["drag"]),abs(b["spatial"]),abs(b["transport"]),
                            abs(b["pressure"]),abs(b["segregation"]))
                max_identity = max(max_identity,abs(b["identity_error"])/scale)
                max_primitive_momentum_error = max(max_primitive_momentum_error,
                    abs(y[2]-data[n,j,5])/max(1.,abs(data[n,j,5])))
                values[n,k] = (y[6]+y[8],y[7]+y[9],b["drag"],b["spatial"],
                               np.nan if b["shear_transfer"] is None else b["shear_transfer"],
                               b["transport"],b["pressure"],b["segregation"])
            for side,(j,k) in enumerate(((first-1,first),(last,last+1))):
                y,z = mapped(j),mapped(k)
                faces[n,side] = 0.5*(y[7]+y[9]+z[7]+z[9])
        if max_identity>2e-7:
            raise AssertionError(f"Spatial chain rule failed on {representation} trajectory: {max_identity}")
        if representation=="table" and max_primitive_momentum_error>1e-8:
            raise AssertionError("Tabulated energy map differs from reconstructed solver momentum")
        all_fields[representation] = values
        dense, local = energy_budget(times,dx,values,faces)
        for n,time in enumerate(times):
            rows.append(dict(representation=representation,time_s=time,
                             **{key:float(value[n]) for key,value in dense.items()}))
        # Keep the original 33-output diagnostic for all convergence comparisons.
        # The denser trajectory is subsampled, never rerun, for sensitivity tests.
        budgets,_ = energy_budget(times[::stride],dx,values[::stride],faces[::stride])
        coarse,_ = energy_budget(times[::(2*stride)],dx,values[::(2*stride)],faces[::(2*stride)])
        for intervals in (16,32,64,128):
            if (len(times)-1)%intervals:
                continue
            skip = (len(times)-1)//intervals
            sampled,_ = energy_budget(times[::skip],dx,values[::skip],faces[::skip])
            sampling.append(dict(representation=representation,intervals=intervals,
                                 residual=float(sampled["residual"][-1]),
                                 local_residual_l1=float(sampled["cumulative_local_residual_l1"][-1]),
                                 abs_spatial=float(sampled["cumulative_abs_spatial"][-1]),
                                 drag_work=float(sampled["drag_work"][-1])))
        summary[representation+"_dense_residual"] = float(dense["residual"][-1])
        summary[representation+"_dense_local_residual_l1"] = float(dense["cumulative_local_residual_l1"][-1])
        for key in ("residual","residual_over_initial","cumulative_local_residual_l1",
                    "cumulative_abs_spatial","spatial_closure","drag_work","energy"):
            summary[representation+"_"+key] = float(budgets[key][-1])
        summary[representation+"_max_identity_error"] = max_identity
        summary[representation+"_momentum_map_difference"] = max_primitive_momentum_error
        summary[representation+"_quadrature_sensitivity"] = float(
            abs(budgets["residual"][-1]-coarse["residual"][-1]))
        np.savez_compressed(case/f"{representation}_energy_fields.npz",times=times,x=x[central],
                            fields=values,local_residual=local,boundary_flux=faces)
        write_csv(case/"energy_budget.csv",rows)
        write_csv(case/"sampling_sensitivity.csv",sampling)
    raw,tab = all_fields["raw"],all_fields["table"]
    summary["same_primitive_spatial_difference_l1"] = float(integrate(
        times[::stride],dx*np.abs(raw[::stride,:,3]-tab[::stride,:,3]).sum(axis=1))[-1])
    summary["same_primitive_drag_difference_l1"] = float(integrate(
        times[::stride],dx*np.abs(raw[::stride,:,2]-tab[::stride,:,2]).sum(axis=1))[-1])
    return summary


def run(solver,generator,workdir,cells,steps,experiment="S1",dense=False):
    if (cells,steps) not in GRIDS or (dense and (cells,steps)!=DENSE_GRID):
        raise ValueError("Unsupported refinement or dense sampling grid")
    workdir.mkdir(parents=True,exist_ok=False)
    tables = prepare_tables(generator,workdir)
    dt = DURATION/steps
    intervals = DENSE_INTERVALS if dense else OUTPUT_INTERVALS
    if steps%intervals:
        raise ValueError("Output intervals must divide the accepted steps")
    times = np.arange(intervals+1)*(DURATION/intervals)
    summaries = []
    final = []
    initial = None
    initial_uniform = None
    for family in FAMILIES:
        case = workdir/family
        table = tables.get(family)
        primitive = [DRAG_DEPTH,DRAG_SPEED,DRAG_SOLID_VOL_PERC/100]
        y = state(primitive,family,table)
        discharge = DRAG_DEPTH*y[2]/sum(y[:2])
        prepare(case,family,cells,"spatial",DRAG_DEPTH,west_discharge=discharge,
                spatial_dt=dt,spatial_end=DURATION,spatial_output=DURATION/intervals)
        expected = dict(T_INIT=T,T_AMBIENT=T,GRAV=G,RHO_S=RHO[0],
                        SP_HEAT_S=CP[0],SP_HEAT_A=CP[1],KIN_VISC_A=1.48e-5,
                        PRES=101300.,SP_GAS_CONST_A=287.051,DIAM_S=1e-4)
        expected["RHEOLOGY%FRICTION_FACTOR"] = CF
        for key,value in expected.items():
            if not np.isclose(parameter(case,key),value,rtol=1e-12,atol=0):
                raise AssertionError(f"Input inconsistent with energy reference: {key}")
        if table is not None:
            shutil.copyfile(workdir/f"{family}.nc",case/f"{family}.nc")
        x = (np.arange(cells)+0.5)*(SPATIAL_LENGTH/cells)
        expected_primitives = initial_primitives(x,experiment)
        if experiment!="S1":
            write_initial_snapshot(case,cells,experiment,family,table)
        log = run_command([str(solver)],case,"solver.log",
                          env={**os.environ,"IMEX_TIMESTEP_DIAGNOSTICS":"all"},timeout=1800)
        check_steps(log,steps,dt)
        _,data,central = analyze(case,family,table,cells=cells,times=times,
                                 initial_speed=None if experiment=="S1" else expected_primitives[:,1],
                                 initial_temperature=None if experiment=="S1" else T)
        alpha = data[0,:,3]*data[0,:,4]/(RHO[0]*data[0,:,1])
        actual = np.column_stack((data[0,:,1],data[0,:,6],alpha))
        if not np.allclose(actual,expected_primitives,rtol=1e-8,atol=1e-10):
            raise AssertionError(f"Initial Gaussian primitives differ: {experiment}/{family}; "
                                 f"max errors={np.max(abs(actual-expected_primitives),axis=0)}")
        scalars = data[0][:,[0,1,2,3,4,6]]
        if initial is None:
            initial = scalars
        elif not np.allclose(initial,scalars,rtol=1e-8,atol=1e-8):
            raise AssertionError("Initial physical primitives differ between families")
        if family=="uniform":
            initial_uniform = data[0].copy()
        elif family=="keim_velocity":
            if not np.allclose(data[0,:,5],initial_uniform[:,5],rtol=1e-8,atol=1e-8):
                raise AssertionError("Velocity-only initial momentum differs from uniform")
            if not np.all(data[0,:,8]>initial_uniform[:,8]):
                raise AssertionError("Velocity-only kinetic energy must exceed uniform")
        result = diagnose(times,data,family,table,central,case)
        summaries.append(dict(experiment=experiment,family=family,cells=cells,steps=steps,
                              output_intervals=intervals,dx=SPATIAL_LENGTH/cells,
                              dt=dt,duration=DURATION,**result))
        write_csv(workdir/"summary.csv",summaries)
        for row in data[-1,central]:
            final.append(dict(experiment=experiment,family=family,cells=cells,steps=steps,x=row[0],h=row[1],
                              mass=row[4],momentum=row[5],solid=row[3]*row[4],
                              speed=row[6],favre=row[7],kinetic=row[8]))
        write_csv(workdir/"final_fields.csv",final)
        print(f"PASS: {family}, cells={cells}, steps={steps}, "
              f"table cumulative residual={result['table_residual']:.8g}",flush=True)


def read_rows(path):
    with path.open(newline="",encoding="ascii") as stream:
        return list(csv.DictReader(stream))


def summarize(source,output,experiment="S1"):
    output.mkdir(parents=True,exist_ok=False)
    rows = [r for f in source.rglob("summary.csv") for r in read_rows(f)
            if r.get("experiment","S1")==experiment]
    lookup = {(r["family"],int(r["cells"]),int(r["steps"])):r for r in rows}
    expected = {(family,cells,steps) for family in FAMILIES for cells,steps in GRIDS}
    if set(lookup)!=expected or len(rows)!=len(expected):
        raise AssertionError("Incomplete or duplicated spatial campaign evidence")
    for family in FAMILIES:
        for label,grids in (("coupled",GRIDS[:4]),("time",(GRIDS[2],GRIDS[4],GRIDS[5]))):
            for coarse,fine in zip(grids,grids[1:]):
                old,new = lookup[family,*coarse],lookup[family,*fine]
                for key in ("table_residual_over_initial","table_cumulative_local_residual_l1"):
                    x,y = abs(float(old[key])),abs(float(new[key]))
                    new[label+"_"+key+"_observed_order"] = np.log2(x/y) if x>0 and y>0 else None
    write_csv(output/"convergence.csv",rows)
    fields = {}
    for path in source.rglob("final_fields.csv"):
        for r in read_rows(path):
            if r.get("experiment","S1")!=experiment:
                continue
            key = (r["family"],int(r["cells"]),int(r["steps"]))
            fields.setdefault(key,[]).append(r)
    differences = []
    for family in FAMILIES:
        for label,grids in (("coupled",GRIDS[:4]),("time",(GRIDS[2],GRIDS[4],GRIDS[5]))):
            for (nc,ns),(fc,fs) in zip(grids,grids[1:]):
                coarse = sorted(fields[family,nc,ns],key=lambda r:float(r["x"]))
                fine = sorted(fields[family,fc,fs],key=lambda r:float(r["x"]))
                ratio = fc//nc
                if len(fine)!=len(coarse)*ratio:
                    raise AssertionError("Incompatible central grids")
                item = dict(family=family,study=label,coarse_cells=nc,coarse_steps=ns,
                            fine_cells=fc,fine_steps=fs)
                for key in ("mass","momentum","solid","h","speed","favre","kinetic"):
                    v = np.array([float(r[key]) for r in coarse])
                    w = np.array([float(r[key]) for r in fine]).reshape(-1,ratio).mean(axis=1)
                    item[key+"_relative_l1"] = float(np.sum(abs(v-w))/np.sum(abs(w)))
                differences.append(item)
    write_csv(output/"trajectory_differences.csv",differences)
    fig,axes = plt.subplots(2,2,figsize=(11,8),layout="constrained")
    for family in FAMILIES:
        for j,(label,grids) in enumerate((("coupled",GRIDS[:4]),("time",(GRIDS[2],GRIDS[4],GRIDS[5])))):
            rs = [lookup[family,*grid] for grid in grids]
            x = [float(r["dx" if j==0 else "dt"]) for r in rs]
            axes[0,j].loglog(x,[abs(float(r["table_residual_over_initial"])) for r in rs],"o-",label=family)
            axes[1,j].loglog(x,[float(r["table_cumulative_local_residual_l1"]) for r in rs],"o-",label=family)
            axes[0,j].set(ylabel="Absolute cumulative residual / E0")
            axes[1,j].set(ylabel="Integrated local absolute residual (J/m)")
            for ax in axes[:,j]:
                ax.set(xlabel="dx (m)" if j==0 else "dt (s)",title=label)
                ax.grid(alpha=0.2)
                ax.legend()
    fig.savefig(output/"energy_convergence.png",dpi=150)
    plt.close(fig)
    print(f"PASS: {experiment} complete 18-run evidence; convergence trends require scientific review",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command",required=True)
    job = sub.add_parser("run")
    for key in ("solver","generator","workdir"):
        job.add_argument("--"+key,type=Path,required=True)
    job.add_argument("--cells",type=int,required=True)
    job.add_argument("--steps",type=int,required=True)
    job.add_argument("--experiment",choices=EXPERIMENTS,default="S1")
    job.add_argument("--dense",action="store_true")
    report = sub.add_parser("summarize")
    report.add_argument("--source",type=Path,required=True)
    report.add_argument("--output",type=Path,required=True)
    report.add_argument("--experiment",choices=EXPERIMENTS,default="S1")
    args = parser.parse_args()
    if args.command=="run":
        run(args.solver.resolve(),args.generator.resolve(),args.workdir.resolve(),args.cells,args.steps,
            args.experiment,args.dense)
    else:
        summarize(args.source.resolve(),args.output.resolve(),args.experiment)


if __name__=="__main__":
    main()
