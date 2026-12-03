#!/usr/bin/env python3
"""Independent smooth, isothermal 1D spatial energy identity for Keim.

Includes smooth thin-layer activation; excludes dry states, temperature gradients and shocks.
H and 2 H U are diagnostic quantities of the bulk hydrostatic closure,
not the actual stratified vertical potential and pressure-work integrals.
"""
import argparse
from pathlib import Path

import numpy as np

from run_spatial_comparison import FAMILIES, prepare_tables
from run_validation import activation_weight, profile_energy_moments
from run_keim_energy_study import write_csv
from validate_offgrid import reference, keim_boundary_fraction

T = 300.
RHO = np.array([2000., 101300./(287.051*T)])
CP = np.array([1617., 998.])
G = 9.81
CF = 0.01
H_MIN = 0.1
H_TRANSITION = 0.2
# Match the existing spatial fixture, including its constant viscosity.
ATTRS = dict(ks=0.1, cf=CF, kappa=0.4, beta=1., gravity=G,
             sutherland_flag=False, kin_visc_c=1.48e-5, diam_s_1=1e-4,
             max_solid_volume_fraction=0.02)


def raw_attributes(family):
    """Use one physical fixture for raw velocity-only and stratified profiles."""
    return dict(ATTRS,solid_profile="uniform_control" if family=="keim_velocity" else "exponential")


def thickness_thresholds(table=None):
    if table is None:
        return H_MIN,H_TRANSITION
    h_min = float(table.attrs["h_min"])
    return h_min,h_min*float(table.attrs["transition_ratio"])


def state(v, family, table=None):
    """Primitive (h,U,alpha) to (Q, component fluxes, kinetic diagnostics)."""
    h, u, alpha = v
    if not (h>0 and u>0 and 0<alpha<0.02):
        raise ValueError("Outside the wet diagnostic domain")
    h_min,h_full = thickness_thresholds(table)
    partial = RHO*np.array([alpha, 1-alpha])
    masses = h*partial
    m = masses.sum()
    x = masses/m
    if family=="uniform" or h<=h_min:
        momentum = m*u
        k = 0.5*m*u*u
        fk = k*u
        j = masses*u
    elif table is None:
        attrs = raw_attributes(family)
        omega = activation_weight(h,h_min,h_full)
        q, flux, _, _ = reference("keim", attrs, h, u, T, x, RHO, CP, activation=omega)
        fk = reference("keim", attrs, h, u, T, x, RHO, CP, kinetic_flux=True, activation=omega)
        momentum, k, j = q[1], 0.5*flux[1], flux[3:]
    else:
        moments = profile_energy_moments(table,h,u,T,x,RHO,CP,component_flux=True)
        momentum,k,fk = moments[:3]
        j = moments[3:]
    if not np.allclose([sum(j), j@ (1/RHO)], [momentum, h*u], rtol=2e-12, atol=2e-12):
        raise AssertionError("Mass or volume flux identity failed")
    H = 0.5*G*h*(m-RHO[1]*h)
    Q = np.r_[masses, momentum]
    # Conservative flux on a flat bed, with the bulk hydrostatic pressure.
    F = np.r_[j, 2*k+H]
    # Return one vector so the same derivative operator applies to all maps.
    return np.r_[Q, F, k, fk, H, 2*H*u, momentum-m*u]


def jacobian(v, family, table=None, relative_step=1e-5):
    """Centered primitive derivatives; no independent frozen moment assumption."""
    v = np.asarray(v, dtype=float)
    columns = []
    for i, value in enumerate(v):
        dv = np.zeros(3)
        dv[i] = relative_step*abs(value)
        columns.append((state(v+dv, family, table)-state(v-dv, family, table))/(2*dv[i]))
    return np.column_stack(columns)


def balance(v, vx, family, table=None, relative_step=1e-5, *, mapped=None):
    """Return chain-rule and decomposed residuals in W/m2 for a smooth state."""
    h, u, alpha = v
    y = state(v, family, table) if mapped is None else mapped
    D = jacobian(v, family, table, relative_step)
    # dQ/dv is invertible when the fixed-inventory momentum tangent is positive.
    if D[2, 1]<=0:
        raise AssertionError("Nonpositive momentum tangent")
    kq = np.linalg.solve(D[:3].T, D[6])
    eq = np.linalg.solve(D[:3].T, D[6]+D[8])
    dx = D@vx
    tau = CF*(y[0]+y[1])/h*u*u
    qt = -dx[3:6]
    qt[2] -= tau
    direct = eq@qt+dx[7]+dx[9]
    # F[2] includes H. Remove H_x from its inertial derivative.
    transport = dx[7]-kq@dx[3:6]+kq[2]*dx[8]
    pressure = (u-kq[2])*dx[8]
    segregation = -0.5*G*h*dx[10]
    spatial = transport+pressure+segregation
    drag = -kq[2]*tau
    if family=="uniform" or h<thickness_thresholds(table)[1]:
        # A prescribed full-profile stress is not assigned to a blended profile.
        shear = None
    else:
        attrs = ATTRS if table is None else table.attrs
        a = 30*h/attrs["ks"]
        d = keim_boundary_fraction(h, attrs)
        norm = (1+1/a)*np.log1p(a*d)-d
        shear = tau*u*((1+1/(a*d))*np.log1p(a*d)-1)/norm
    return dict(chain_rule=direct, spatial=spatial, transport=transport,
                pressure=pressure, segregation=segregation, drag=drag,
                identity_error=direct-spatial-drag, K_P=kq[2],
                K_ms=kq[0], K_ma=kq[1], shear_transfer=shear,
                drag_closure=None if shear is None else drag+shear)


def velocity_formula(v, vx, table=None, step=1e-5):
    """Independent reduced expression for constant mixture density."""
    h, u, alpha = v
    hx, ux, ax = vx
    if ax!=0:
        raise ValueError("Constant composition required")
    rho = RHO @ np.array([alpha, 1-alpha])
    def moments(depth):
        y = state([depth,u,alpha], "keim_velocity", table)
        return np.array([2*y[6]/(rho*depth*u*u), 2*y[7]/(rho*depth*u**3)])
    A, B = moments(h)
    Ap, Bp = (moments(h*(1+step))-moments(h*(1-step)))/(2*h*step)
    ch = (B+A)/2-A*A+h/2*(Bp-(2*A+1)*Ap)
    # K_h at fixed U contains A+h*A'; h_t also contains -h*U_x.
    cu = 1.5*B+0.5*A-2*A*A-0.5*h*Ap
    return rho*(ch*u**3*hx+cu*h*u*u*ux+(1-A)*G*(1-RHO[1]/rho)*h*u*hx)


def verify(tables, output):
    """Exercise all gradient directions, including mixed gradients."""
    rows = []
    for representation in ("raw", "table"):
        for family in FAMILIES:
            table = tables.get(family) if representation=="table" else None
            for v in ([0.613, 19.73, 0.00051], [0.687, 23.17, 0.00073],
                      [0.731, 17.31, 0.00039]):
                v = np.array(v)
                for label, vx in (
                        ("homogeneous", [0.,0.,0.]), ("depth", [0.008,0.,0.]),
                        ("velocity", [0.,0.1,0.]), ("composition", [0.,0.,1e-5]),
                        ("mixed", [0.008,-0.1,1e-5])):
                    vx = np.array(vx)
                    b = balance(v,vx,family,table)
                    fine = balance(v,vx,family,table,5e-6)
                    scale = max(1.,abs(b["drag"]),abs(b["transport"]),abs(b["pressure"]),
                                abs(b["segregation"]))
                    error = abs(b["identity_error"])/scale
                    refinement = max(abs(b[k]-fine[k]) for k in
                                     ("spatial","drag","K_P"))/scale
                    row = dict(representation=representation,family=family,h=v[0],u=v[1],
                               alpha=v[2],gradient=label,**b,
                               normalized_identity_error=error,normalized_refinement_error=refinement)
                    if family=="keim_velocity" and vx[2]==0:
                        reduced = velocity_formula(v,vx,table)
                        row.update(reduced_spatial=reduced, reduced_error=reduced-b["spatial"])
                    rows.append(row)
                    write_csv(output/"reference_checks.csv",rows)
                    if error>2e-7 or refinement>2e-6:
                        raise AssertionError(f"Spatial chain rule or derivative refinement failed: {row}")
                    if family=="uniform" and abs(b["spatial"])>2e-7*scale:
                        raise AssertionError("Uniform spatial residual is not zero")
                    if label=="homogeneous" and b["spatial"]!=0:
                        raise AssertionError("Homogeneous spatial residual is not zero")
                    if family=="keim_velocity" and vx[2]==0:
                        if abs(row["reduced_error"])>2e-7*scale:
                            raise AssertionError(f"Reduced velocity-only identity failed: {row}")
    print(f"PASS: {len(rows)} raw/table spatial energy reference checks",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generator",type=Path,required=True)
    parser.add_argument("--workdir",type=Path,required=True)
    args = parser.parse_args()
    output = args.workdir.resolve()
    output.mkdir(parents=True,exist_ok=False)
    tables = prepare_tables(args.generator.resolve(),output)
    verify(tables,output)


if __name__=="__main__":
    main()
