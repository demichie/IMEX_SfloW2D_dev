#!/usr/bin/env python3
"""Offline Keim equilibrium-profile energy study; no solver or table interpolation."""
import argparse
import csv
from itertools import product
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "TESTS/TEST_VERTICAL_PROFILES"))
from validate_offgrid import grid, keim_concentration

ATTRS = dict(ks=0.1, cf=0.01, kappa=0.4, beta=1.0, gravity=9.81,
             sutherland_flag=True, muRef_Suth=1.716e-5, Tref_Suth=273.15, S_mu=110.4)
PRESSURE = 101300.0
GAS_CONSTANT = 287.051
SOLID_DENSITY = 2000.0
SOLID_LIMIT = 0.02
AXES = dict(h_m=[0.3, 0.6, 1., 5., 10.], u_m_s=[10., 20., 40.],
            diameter_um=[10., 50., 100., 250., 500.],
            mean_solid_volume_fraction=[0.0001, 0.0005, 0.001, 0.005],
            temperature_K=[300., 600., 900.])


def evaluate(h, u, diameter, alpha, t, order=256, *, kinematic_viscosity=None):
    """Integrate raw full Keim profiles and their speed derivatives.

    For fixed h and thermodynamics, decay is proportional to 1/U.
    Differentiate the normalized exponential, including its normalization.
    Derivatives returned here are multiplied by U.
    """
    attrs = dict(ATTRS, diam_s_1=diameter*1e-6)
    if kinematic_viscosity is not None:
        attrs.update(sutherland_flag=False, kin_visc_c=kinematic_viscosity)
    rho = np.array([SOLID_DENSITY, PRESSURE/(GAS_CONSTANT*t)])
    d, decay, norm, ws = keim_concentration(attrs, h, u, t, rho)
    lam, gnorm, settling = decay[0], norm[0], ws[0]
    basal = alpha/gnorm
    result = dict(delta_m=h*d, boundary_fraction=d, settling_m_s=settling,
                  settling_ratio=settling/u, basal_solid_volume_fraction=basal)
    if basal > SOLID_LIMIT:
        return dict(result, status="excluded_basal_limit")
    z, w = grid(d, order, [16/lam] if lam*d > 16 else [])
    y = np.minimum(z, d)
    shape = np.log1p(30*h/attrs["ks"]*y)
    f = shape/(w @ shape)
    g = np.exp(-lam*y)/gnorm
    udg = lam*g*(y-w @ (g*y))
    density = rho[1]+(rho[0]-rho[1])*alpha*g
    ud_density = (rho[0]-rho[1])*alpha*udg
    mean_density = rho[1]+(rho[0]-rho[1])*alpha
    mass = h*mean_density
    a2, a3 = [w @ f**n for n in (2, 3)]
    b = np.array([w @ (density*f**n)/mean_density for n in (1, 2, 3)])
    db = np.array([w @ (ud_density*f**n)/mean_density for n in (1, 2, 3)])
    # Integrate the log-layer mean analytically, without the upper plateau.
    ad = 30*h*d/attrs["ks"]
    s = ((1+1/ad)*np.log1p(ad)-1)/(w @ shape)
    # Check physical and mathematical identities before reporting diagnostics.
    if (abs(w @ g-1)>1e-10 or abs(w @ f-1)>1e-10
            or abs(w @ udg)>1e-9 or np.min(density)<=0
            or np.min(b)<=0 or b[1]<b[0]**2-1e-10
            or b[2]*b[0]<b[1]**2-1e-10):
        raise AssertionError("Profile normalization or moment inequality failed")
    tangent = b[0]+db[0]
    # A nonpositive tangent is scientific evidence, not a division opportunity.
    loss = (b[1]+0.5*db[1])/tangent if tangent>0 else np.nan
    chi = b[1]/b[0]**2
    tau = mean_density*attrs["cf"]*u*u
    kinetic = 0.5*mass*u*u*b[1]
    potential = attrs["gravity"]*h*h*(w @ (density*z))
    # dE_z/dt divided by tau*U, along the homogeneous momentum equation.
    potential_rate = (-attrs["gravity"]*h*h*(w @ (ud_density*z))
                      /(mass*u*u*tangent)) if tangent>0 else np.nan
    return dict(result, status="accepted" if tangent>0 else "nonpositive_tangent",
                mean_density_kg_m3=mean_density, mass_kg_m2=mass, A2=a2, A3=a3,
                B1=b[0], B2=b[1], B3=b[2], U_dB1_dU=db[0], U_dB2_dU=db[1],
                U_dB3_dU=db[2], momentum_tangent=tangent,
                favre_speed_m_s=u*b[0], chi=chi,
                kinetic_J_m2=kinetic, kinetic_flux_W_m=0.5*mass*u**3*b[2],
                shear_kinetic_J_m2=kinetic*(1-1/chi),
                shear_kinetic_fraction=1-1/chi,
                vertical_potential_J_m2=potential,
                vertical_potential_rate_over_tau_U=potential_rate,
                tau_U_W_m2=tau*u, loss_factor=loss, shear_factor=s,
                kinetic_loss_W_m2=tau*u*loss, shear_transfer_W_m2=tau*u*s,
                kinetic_residual_W_m2=tau*u*(loss-s),
                kinetic_residual_factor=loss-s,
                residual_over_loss=(loss-s)/loss if loss>0 else np.nan,
                velocity_only_residual_factor=a2-s,
                velocity_only_residual_over_loss=(a2-s)/a2)


def verify(args, row):
    """Independent quadrature refinement and centered speed derivative checks."""
    fine = evaluate(*args, order=512)
    keys = ("A2", "A3", "B1", "B2", "B3", "U_dB1_dU", "U_dB2_dU", "U_dB3_dU",
            "shear_factor", "momentum_tangent")
    quadrature = max(abs(row[k]-fine[k]) for k in keys)
    # Do not evaluate a finite difference across the physical domain boundary.
    u = args[1]
    derivative_errors = []
    for step in (1e-4, 5e-5):
        lo = evaluate(args[0], u*(1-step), *args[2:])
        hi = evaluate(args[0], u*(1+step), *args[2:])
        if "B1" not in lo or "B1" not in hi:
            continue
        derivative_errors.append(max(abs((hi[f"B{n}"]-lo[f"B{n}"])/(2*step)
                                         -row[f"U_dB{n}_dU"]) for n in (1, 2, 3)))
    derivative = max(derivative_errors, default=np.nan)
    return quadrature, derivative


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="ascii") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def run(output):
    output.mkdir(parents=True, exist_ok=False)
    rows = []
    for args in product(*AXES.values()):
        row = dict(zip(AXES, args))
        row.update(evaluate(*args))
        if "B1" in row:
            qerr, derr = verify(args, row)
            row.update(quadrature_abs_error=qerr, derivative_abs_error=derr)
        rows.append(row)
    write_csv(output/"samples.csv", rows)
    accepted = [r for r in rows if r["status"]=="accepted"]
    excluded = [r for r in rows if r["status"]!="accepted"]
    if excluded:
        write_csv(output/"excluded.csv", excluded)
    if not accepted:
        raise AssertionError("No admissible states")
    quantities = ("B1", "B2", "B3", "chi", "momentum_tangent", "shear_kinetic_fraction",
                  "loss_factor", "shear_factor", "kinetic_residual_factor",
                  "residual_over_loss", "velocity_only_residual_factor",
                  "vertical_potential_rate_over_tau_U")
    summary = []
    for axis in ("all", *AXES):
        for value in ([None] if axis=="all" else AXES[axis]):
            group = [r for r in accepted if axis=="all" or r[axis]==value]
            attempted = sum(axis=="all" or r[axis]==value for r in rows)
            for name in quantities:
                values = np.array([r[name] for r in group])
                values = values[np.isfinite(values)]
                record = dict(axis=axis, value=value, quantity=name,
                              attempted=attempted, accepted=len(group), finite=len(values))
                if len(values):
                    record.update(min=float(values.min()), median=float(np.median(values)),
                                  p95=float(np.percentile(values, 95)), max=float(values.max()))
                summary.append(record)
    write_csv(output/"summary.csv", summary)
    verified = [r for r in rows if "B1" in r]
    qmax = max(r["quadrature_abs_error"] for r in verified)
    derivatives = [r["derivative_abs_error"] for r in verified
                   if np.isfinite(r["derivative_abs_error"])]
    dmax = max(derivatives, default=np.nan)
    metadata = dict(axes=AXES, closure=ATTRS, pressure_Pa=PRESSURE,
                    solid_density_kg_m3=SOLID_DENSITY, gas_constant=GAS_CONSTANT,
                    basal_solid_limit=SOLID_LIMIT, attempted=len(rows),
                    accepted=len(accepted), excluded_basal=sum(r["status"]=="excluded_basal_limit"
                                                               for r in rows),
                    nonpositive_tangent=sum(r["status"]=="nonpositive_tangent" for r in rows),
                    quadrature_max_abs_error=qmax, derivative_max_abs_error=dmax,
                    derivative_checked=len(derivatives), numpy=np.__version__, scipy=scipy.__version__)
    (output/"metadata.json").write_text(json.dumps(metadata, indent=2)+"\n")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    for h in AXES["h_m"]:
        group = [r for r in accepted if r["h_m"]==h]
        axes[0].scatter([r["settling_ratio"] for r in group],
                        [r["kinetic_residual_factor"] for r in group], s=9, label=f"h={h:g} m")
        axes[1].scatter([r["basal_solid_volume_fraction"]*100 for r in group],
                        [r["shear_kinetic_fraction"]*100 for r in group], s=9)
    axes[0].set(xscale="log", xlabel="Settling speed / geometric speed",
                ylabel="Kinetic residual / basal power")
    axes[0].axhline(0, color="black", linewidth=0.7)
    axes[0].legend()
    axes[1].set(xlabel="Basal solid volume fraction (%)",
                ylabel="Resolved vertical shear kinetic energy (%)")
    fig.savefig(output/"energy_indicators.png", dpi=180)
    plt.close(fig)
    # Numerical gates only: nonzero physical residuals are not failures.
    if len(rows)!=900 or qmax>1e-8 or not derivatives or dmax>1e-6:
        raise AssertionError("Offline quadrature or derivative verification failed")
    print(json.dumps(metadata, indent=2))


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    run(parser.parse_args().output)
