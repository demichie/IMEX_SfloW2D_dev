#!/usr/bin/env python3
"""Independent off-grid checks of the packed Keim terminal-speed and basal envelopes."""
import sys
from pathlib import Path

import numpy as np
from scipy.io import netcdf_file
from scipy.interpolate import RegularGridInterpolator

from validate_offgrid import check, text, settling, keim_boundary_fraction


def direct(attrs, t, y):
    """Separate Wilke reference in normalized mole fractions and independent drag root."""
    ng = len(y)
    r = np.array([attrs["air_gas_constant"]] +
                 [attrs[f"settling_gas_constant_{i+1}"] for i in range(ng)])
    fractions = np.r_[1-y.sum(), y]
    rc = attrs["pressure"]/(t*(fractions @ r))
    if attrs["sutherland_flag"]:
        def sutherland(mu0, t0, s):
            return mu0*(t/t0)**1.5*(t0+s)/(t+s)
        mu = [sutherland(attrs["muRef_Suth"], attrs["Tref_Suth"], attrs["S_mu"])]
        for i in range(ng):
            law = text(attrs[f"settling_viscosity_model_{i+1}"])
            if law == "H2O":
                b = 647.096/t
                mu.append(1e-4/np.sqrt(b)/(1.67752+2.20462*b+0.6366564*b*b-0.241605*b**3))
            else:
                check(law == "CO2", "unexpected reference gas law")
                mu.append(sutherland(1.370e-5, 273, 222))
        mu = np.asarray(mu)
        mole = fractions*r/(fractions @ r)
        ratio = r[:, None]/r[None, :]
        phi = (1+np.sqrt(mu[:, None]/mu[None, :])*ratio**0.25)**2/np.sqrt(8*(1+1/ratio))
        nu = np.sum(mole*mu/(phi @ mole))/rc
    else:
        nu = attrs["kin_visc_c"]
    return np.array([settling(attrs[f"diam_s_{i+1}"], attrs[f"rho_s_{i+1}"], rc, nu,
                              attrs["gravity"]) for i in range(int(attrs["n_solid"]))])


def weights(y, subdivisions, packed):
    """Return local composition vertices independently from the Fortran stencil."""
    a = min(subdivisions-1, int(np.floor(y[0]*subdivisions)))
    u = y[0]*subdivisions-a
    if len(y) == 1:
        return [packed[(a, 0)], packed[(a+1, 0)]], np.array([1-u, u])
    b = min(subdivisions-a-1, int(np.floor(y[1]*subdivisions)))
    v = y[1]*subdivisions-b
    if u+v <= 1 or a+b == subdivisions-1:
        coords = [(a, b), (a+1, b), (a, b+1)]
        w = [1-u-v, u, v]
    else:
        coords = [(a+1, b+1), (a, b+1), (a+1, b)]
        w = [u+v-1, 1-u, 1-v]
    return [packed[p] for p in coords], np.array(w)


def verify(path):
    with netcdf_file(path, "r", mmap=False) as nc:
        attrs = dict(nc._attributes)
        ng = int(attrs["settling_n_add_gas"])
        n = int(attrs["settling_composition_subdivisions"])
        ns = int(attrs["n_solid"])
        check(ng in (1, 2) and n > 0, "invalid gas mesh")
        vertices = [(a, b) for a in range(n+1)
                    for b in range((n-a+1) if ng == 2 else 1)]
        packed = {p: i for i, p in enumerate(vertices)}
        check(np.array_equal(nc.variables["composition_vertex"][:], np.arange(1, len(vertices)+1)),
              "invalid vertex axis")
        temp = nc.variables["temperature"][:].copy()
        h = nc.variables["thickness"][:].copy()
        q = nc.variables["settling_ratio"][:].copy()
        nominal, upper = [], []
        for i in range(ns):
            for prefix, destination in (("settling_speed", nominal), ("settling_speed_upper", upper)):
                var = nc.variables[f"{prefix}_{i+1}"]
                check(var.dimensions == ("temperature", "composition_vertex"), "wrong packed field order")
                check(text(var.units) == "m s-1", "wrong settling units")
                destination.append(var[:].copy())
        nominal, upper = np.asarray(nominal), np.asarray(upper)
        check(np.all(np.isfinite(nominal)) and np.all(nominal > 0) and np.all(upper >= nominal),
              "invalid speed data")
        for key in ("solid_first", "solid_second", "solid_bottom", "basal_bound"):
            check(nc.variables[key].dimensions == ("settling_ratio", "thickness"),
                  "moment dimensions changed")
        bound = RegularGridInterpolator((q, h), nc.variables["basal_bound"][:].copy())

    def lookup(t, y):
        v, w = weights(y, n, packed)
        i = min(len(temp)-2, max(0, np.searchsorted(temp, t, side="right")-1))
        f = (t-temp[i])/(temp[i+1]-temp[i])
        low = nominal[:, i, v] @ w
        high = nominal[:, i+1, v] @ w
        val = (1-f)*low+f*high
        envelope = (1-f)*(upper[:, i, v] @ w)+f*(upper[:, i+1, v] @ w)
        return val, envelope, (i, tuple(v))

    rng = np.random.default_rng(62513)
    # Exact pure-gas vertices, absent and trace species, and independent interior samples.
    states = [np.zeros(ng), *np.eye(ng), np.full(ng, 1e-12)]
    states += list(rng.dirichlet(np.ones(ng+1), size=512)[:, 1:])
    worst = worst_t = worst_y = 0.0
    slope_samples = 0
    for y in states:
        t = rng.uniform(temp[0], temp[-1])
        depth = rng.uniform(h[0], h[-1])
        u = rng.uniform(attrs["speed_min"], attrs["speed_max"])
        ref = direct(attrs, t, y)
        val, envelope, cell = lookup(t, y)
        worst = max(worst, float(np.max(np.abs(val/ref-1))))
        check(np.all(envelope >= np.maximum(ref, val)*(1-1e-10)), "off-grid upper speed violated")
        check(np.all(val/u >= q[0]) and np.all(envelope/u <= q[-1]), "ratio coverage violated")
        d = keim_boundary_fraction(depth, attrs)
        a = 30*depth/attrs["ks"]
        norm = (1+1/a)*np.log1p(a*d)-d
        diffusivity = attrs["beta"]*attrs["cf"]*norm*(depth*d/6+attrs["ks"]/60)
        lam = ref/u*depth/diffusivity
        gnorm = -np.expm1(-lam*d)/lam+(1-d)*np.exp(-lam*d)
        check(np.all(1/gnorm <= bound(np.column_stack((envelope/u, np.full(ns, depth))))*(1+1e-10)),
              "off-grid basal envelope violated")

        if min(*y, 1-y.sum()) <= 2e-6 or min(t-temp[0], temp[-1]-t) <= 0.002:
            continue
        dt, dy = 1e-3, 1e-6
        tp, _, cp = lookup(t+dt, y)
        tm, _, cm = lookup(t-dt, y)
        if cp != cell or cm != cell:
            continue
        slope = (direct(attrs, t+dt, y)-direct(attrs, t-dt, y))/(2*dt)
        worst_t = max(worst_t, float(np.max(np.abs((tp-tm)/(2*dt)-slope)/ref)*t))
        for j in range(ng):
            yp, ym = y.copy(), y.copy()
            yp[j] += dy
            ym[j] -= dy
            vp, _, cp = lookup(t, yp)
            vm, _, cm = lookup(t, ym)
            if cp != cell or cm != cell:
                continue
            slope = (direct(attrs, t, yp)-direct(attrs, t, ym))/(2*dy)
            worst_y = max(worst_y, float(np.max(np.abs((vp-vm)/(2*dy)-slope)/ref)))
            slope_samples += 1
    # The independent off-grid value gate uses the total reference tolerance,
    # separately from the generator's smaller auxiliary midpoint budget.
    check(worst <= float(attrs["interpolation_tolerance"]), "off-grid settling value error")
    check(slope_samples > 0, "no interior derivative samples")
    check(max(worst_t, worst_y) <= float(attrs["settling_slope_tolerance"]), "off-grid settling slope error")
    print(f"PASS: {Path(path).name}, {len(states)} states, {slope_samples} slopes, "
          f"value={worst:.6g}, T slope={worst_t:.6g}, Y slope={worst_y:.6g}")


if __name__ == "__main__":
    for filename in sys.argv[1:]:
        verify(filename)
