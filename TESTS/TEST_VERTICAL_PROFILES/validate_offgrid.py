#!/usr/bin/env python3
"""Offline accuracy experiment on generated NetCDF files, not a solver reader.

Independent SciPy integration and root solving are confined to the tests.
The same physical samples are evaluated on every resolution. No generator
profile routine or midpoint error estimate is used as the reference.
"""
import argparse
import csv
import json
from pathlib import Path
import re
import subprocess
from time import perf_counter

import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.io import netcdf_file
from scipy.optimize import brentq
from scipy.special import lambertw, roots_legendre


FIELDS = ("conservative", "flux", "coefficient", "velocity", "temperature", "volume_fraction")
# Numerical study gates, not production accuracy requirements.
FINE_LIMIT = 0.008
ADAPTIVE_TOL = 0.002
N_SAMPLE = 96
NODES, WEIGHTS = roots_legendre(256)
NODES = (NODES + 1) / 2
WEIGHTS = WEIGHTS / 2


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def text(value):
    return value.decode("ascii") if isinstance(value, bytes) else str(value)


class Table:
    """Test-only generic lookup of independent axes and canonical aliases."""

    def __init__(self, path):
        self.axes = {}
        self.fields = {}
        with netcdf_file(path, "r", mmap=False) as nc:
            self.attrs = dict(nc._attributes)
            check(text(nc.schema) == "imex_vertical_volume_moments", "wrong schema")
            check(int(nc.schema_version) == 1, "wrong schema version")
            check(text(nc.validation_status) == "reference_sampled", "incomplete table")
            if text(nc.family) != "uniform":
                h_min, h_max, ratio = (float(self.attrs[k]) for k in ("h_min", "h_max", "transition_ratio"))
                check(0 < h_min < h_min*ratio <= h_max, "invalid thickness metadata")
            for name in nc.dimensions:
                var = nc.variables[name]
                axis = np.array(var[:], dtype=float)
                check(var.dimensions == (name,), f"invalid axis {name}")
                check(len(axis) >= 2 and np.all(np.diff(axis) > 0), f"nonmonotone axis {name}")
                self.axes[name] = axis
            if "thickness" in self.axes:
                check(self.axes["thickness"][0] == float(self.attrs["h_min"]) and
                      self.axes["thickness"][-1] == float(self.attrs["h_max"]), "thickness axis/metadata mismatch")
            for name, var in nc.variables.items():
                if name in self.axes:
                    continue
                dims = var.dimensions
                data = np.array(var.data, dtype=float)
                check(np.all(np.isfinite(data)), f"nonfinite dataset {name}")
                check(text(var.units) == "1", f"wrong moment units {name}")
                # NetCDF Fortran stores dimensions in reverse order. Use the
                # dimensions declared in the file, never a hard-coded transpose.
                value = (RegularGridInterpolator(tuple(self.axes[d] for d in dims),
                                                 data, bounds_error=True)
                         if dims else data.item())
                for key in text(var.provides).split():
                    check(key not in self.fields, f"duplicate alias {key}")
                    self.fields[key] = (dims, value)

    def get(self, key, coordinates):
        dims, data = self.fields[key]
        return float(data([[coordinates[d] for d in dims]])[0]) if dims else data

    def solid(self, key, i, coordinates):
        indexed = f"{key}_{i+1}"
        return self.get(indexed if indexed in self.fields else key, coordinates)

    def basal_bounds(self, coords, count):
        """Conservative local envelope, interpolated on the ordinary moment axes."""
        bounds = np.array([self.get(f"basal_bound_{i+1}", coords) for i in range(count)])
        check(np.all(np.isfinite(bounds)) and np.all(bounds >= 1), "invalid local basal envelope")
        return bounds

    def check_domain(self, coords, x, rho):
        for name, axis in self.axes.items():
            if not axis[0] <= coords[name] <= axis[-1]:
                raise ValueError(f"outside axis {name}")
        if np.any(x < 0) or not np.isclose(x.sum(), 1, rtol=0, atol=1e-12):
            raise ValueError("invalid composition")
        kind = text(self.attrs["domain_kind"])
        if kind == "local_basal_volume_bound":
            alpha = x/rho / np.sum(x/rho)
            bounds = self.basal_bounds(coords, len(x)-1)
            if alpha[:-1] @ bounds > float(self.attrs["max_solid_volume_fraction"]):
                raise ValueError("coupled basal bound exceeded")
        elif kind not in ("rectangular_reduced", "composition_simplex"):
            raise ValueError(f"unsupported domain {kind}")


def grid(split=1.0, order=256, extra=()):
    """High-order graded Gauss-Legendre rule independent of the Fortran rule."""
    nodes, weights = (NODES, WEIGHTS) if order == 256 else roots_legendre(order)
    if order != 256:
        nodes, weights = (nodes+1)/2, weights/2
    edges = sorted(set([0., split, 1., *extra]))
    z = np.concatenate([a+(b-a)*nodes**4 for a, b in zip(edges, edges[1:])])
    w = np.concatenate([4*(b-a)*nodes**3*weights for a, b in zip(edges, edges[1:])])
    return z, w


def direct(h, u, rho, cp, w, f, temperature, alpha, ends, alpha_ends):
    """Integrate actual local partial densities and fluxes; no moment assembly."""
    partial = alpha*rho
    mass = partial.sum(axis=1)
    heat = (partial @ cp)*temperature
    q = h*np.r_[w@mass, u*(w@(mass*f)), w@heat, w@partial]
    flux = h*np.r_[u*(w@(mass*f)), u*u*(w@(mass*f*f)),
                   u*(w@(heat*f)), u*((w*f)@partial)]
    return q, flux, ends, alpha_ends


def from_table(table, h, u, t, x, rho, cp, coords):
    """Independent assembly of raw family moments, before thin-layer blending."""
    table.check_domain(coords, x, rho)
    density = 1/np.sum(x/rho)
    alpha = density*x/rho
    bulk = np.array([table.get("bulk_"+k, coords) for k in ("f1", "f2", "t", "ft")])
    v = np.array([[alpha[i]*table.solid("solid_"+k, i, coords)
                   for k in ("f1", "f2", "t", "ft")] for i in range(len(x)-1)])
    v = np.vstack((v, bulk-v.sum(axis=0)))
    check(np.min(v) >= -1e-12, "negative volume moment")
    m = v*rho[:, None]
    q = h*np.r_[density, u*m[:, 0].sum(), t*(cp@m[:, 2]), density*x]
    flux = h*np.r_[u*m[:, 0].sum(), u*u*m[:, 1].sum(),
                   u*t*(cp@m[:, 3]), u*m[:, 0]]
    check(abs(q[0]-sum(q[3:])) <= 1e-12*q[0], "mass closure")
    check(abs(flux[0]-sum(flux[3:])) <= 1e-12*max(1, abs(flux[0])), "flux closure")
    check(abs(flux[0]-q[1]) <= 1e-12*max(1, abs(q[1])), "mass/momentum consistency")
    ends = np.array([[u*table.get("f_"+side, coords),
                      t*table.get("temperature_"+side, coords)] for side in ("bottom", "top")])
    ae = np.array([[alpha[i]*table.solid("solid_"+side+"_factor", i, coords)
                    for i in range(len(x)-1)] for side in ("bottom", "top")])
    ae = np.column_stack((ae, 1-ae.sum(axis=1)))
    check(np.min(ae) >= -1e-12 and np.max(ae) <= 1+1e-12, "invalid boundary fractions")
    if "max_solid_volume_fraction" in table.attrs:
        check(np.max(ae[:, :-1].sum(axis=1)) <= float(table.attrs["max_solid_volume_fraction"]),
              "interpolated concentration outside domain")
    return q, flux, ends, ae


def settling(diameter, rho, rc, nu, gravity):
    """Independent solution of the Schiller-Naumann force balance in Re."""
    target = (4/3)*(rho/rc-1)*diameter*gravity*(diameter/nu)**2
    cd = 24*(1+0.15*1000**0.687)/1000
    if target >= cd*1000**2:
        re = np.sqrt(target/cd)
    else:
        re = brentq(lambda re: 24*re*(1+0.15*re**0.687)-target, 0, 1000, xtol=1e-13)
    return re*nu/diameter


def keim_critical_depth(attrs):
    """Critical depth from the original Python tool's Lambert W expression."""
    a = 1+attrs["kappa"]/np.sqrt(attrs["cf"])
    return attrs["ks"]/30*(-a/lambertw(-a*np.exp(-a)).real-1)


def keim_boundary_fraction(h, attrs):
    """Original tool's closed form, independent of generator bisection."""
    critical = keim_critical_depth(attrs)
    if h <= critical*(1+4*np.finfo(float).eps):
        return 1.0
    hr = h/attrs["ks"]
    b = hr+1/30
    d = hr*attrs["kappa"]/np.sqrt(attrs["cf"])/b-1/(30*b)
    return (-b*lambertw(-np.exp(d)/(30*b)).real-1/30)/hr


def check_keim_reference(attrs, states):
    """Compare the original tool with the IMEX closure, without changing either."""
    worst_iteration = 0.
    worst_difference = 0.
    for h, u, t, x, rho, cp, coords in states:
        rc = rho[-1]
        if attrs["sutherland_flag"]:
            nu = (attrs["muRef_Suth"]*(t/attrs["Tref_Suth"])**1.5
                  *(attrs["Tref_Suth"]+attrs["S_mu"])/(t+attrs["S_mu"])/rc)
        else:
            nu = attrs["kin_visc_c"]
        inv_sqrt_drag = 1.
        for i in range(len(x)-1):
            diameter = attrs[f"diam_s_{i+1}"]
            scale = np.sqrt(0.75*(rho[i]/rc-1)*diameter*attrs["gravity"])
            ws = scale*inv_sqrt_drag
            for _ in range(20):
                reynolds = diameter*ws/nu
                inv_sqrt_drag = np.sqrt(reynolds/(24*(1+0.15*reynolds**0.687)))
                ws = scale*inv_sqrt_drag
            # The original tool uses 3/4, whereas the IMEX force balance
            # uses 4/3. Do not silently equate or change the two closures.
            target = 0.75*(rho[i]/rc-1)*diameter*attrs["gravity"]*(diameter/nu)**2
            original = brentq(lambda re: 24*re*(1+0.15*re**0.687)-target,
                              0, 1000, xtol=1e-13)*nu/diameter
            exact = settling(diameter, rho[i], rc, nu, attrs["gravity"])
            check(diameter*exact/nu < 1000, "original settling comparison outside common drag regime")
            worst_iteration = max(worst_iteration, abs(ws/original-1))
            worst_difference = max(worst_difference, abs(original/exact-1))
            check(worst_iteration<1e-5, "original settling iteration disagrees with its own force balance")
            check(original<exact, "expected difference between settling prefactors")
        a = 30*h/attrs["ks"]
        target = attrs["kappa"]/np.sqrt(attrs["cf"])
        log_mean = lambda d: (1+1/a)*np.log1p(a*d)-d
        d_ref = keim_boundary_fraction(h, attrs)
        if log_mean(1) > target:
            check(abs(log_mean(d_ref)-target)<1e-10, "Lambert W boundary-layer constraint")
        else:
            check(abs(d_ref-1)<1e-7, "full-depth reference boundary layer")
    return dict(original_iteration_error=worst_iteration, original_imex_settling_difference=worst_difference)


def check_biagioli_reference(attrs, states, refs):
    """Check the published beta_T formula (Eq. 18) on the reference states."""
    n, m = attrs["thermal_n"], attrs["thermal_m"]
    kf, ks, ts = attrs["k_fl"], attrs["k_soil"], attrs["soil_temperature"]
    beta = 1+ks*(2*n-1)**2/(4*n*n*(2*n*n*m*kf+(2*n-1)*ks))
    worst = 0.
    for state, ref in zip(states, refs):
        q, flux = ref[:2]
        t, u = state[2], state[1]
        expected = 1+(beta-1)*(1-ts/t)
        worst = max(worst, abs(flux[2]/(u*q[2])-expected))
    check(worst<2e-10, "Biagioli published thermal advection factor")
    return dict(published_beta_t=beta, published_thermal_factor_error=worst)


def check_cerminara_reference(attrs):
    """Integrate the stationary velocity fit of the published benchmark."""
    a, chi = attrs["shape_a"], attrs["chi"]
    z, w = grid()
    eta = (1+chi)*z
    shape = eta**a*np.exp(-((eta-1)/chi)**2-a*(eta-1))
    mean = float(6.451*(w@shape))
    thickness = 0.2751*(1+chi)
    check(abs(thickness-1.265)<0.001, "Cerminara stationary fit thickness")
    # Table 5 reports 4.80 m/s; the direct integral of Table 3 gives
    # a different value. Report both, rather than tuning the shape.
    return dict(stationary_fit_mean_speed=mean, reported_mean_speed=4.80,
                stationary_fit_thickness=thickness)


def keim_concentration(attrs, h, u, t, rho):
    """Independent Lambert W geometry and analytic concentration normalization."""
    ks, cf, kappa, beta = (attrs[k] for k in ("ks", "cf", "kappa", "beta"))
    d = keim_boundary_fraction(h, attrs)
    if attrs["sutherland_flag"]:
        nu = (attrs["muRef_Suth"]*(t/attrs["Tref_Suth"])**1.5
              *(attrs["Tref_Suth"]+attrs["S_mu"])/(t+attrs["S_mu"])/rho[-1])
    else:
        nu = attrs["kin_visc_c"]
    eps = beta*kappa*u*np.sqrt(cf)*(h*d/6+ks/60)
    decay = np.array([settling(attrs[f"diam_s_{i+1}"], rho[i], rho[-1],
                               nu, attrs["gravity"])*h/eps for i in range(len(rho)-1)])
    norm = np.ones_like(decay)
    positive = decay > 0
    lam = decay[positive]
    norm[positive] = -np.expm1(-lam*d)/lam+(1-d)*np.exp(-lam*d)
    return d, decay, norm


def check_local_bounds(table, state):
    h, u, t, x, rho, cp, coords = state
    _, _, norm = keim_concentration(table.attrs, h, u, t, rho)
    bounds = table.basal_bounds(coords, len(x)-1)
    interpolated = np.array([table.solid("solid_bottom_factor", i, coords) for i in range(len(x)-1)])
    check(np.all(1/norm <= bounds*(1+1e-12)), "local envelope below independent basal factor")
    check(np.all(interpolated <= bounds*(1+1e-12)), "local envelope below interpolated basal factor")
    return float(np.max(bounds*norm))


def reference(family, attrs, h, u, t, x, rho, cp, order=256):
    """Independent local profiles and quadrature for one canonical wet state."""
    mean_alpha = x/rho / np.sum(x/rho)
    if family == "biagioli":
        n, m = attrs["thermal_n"], attrs["thermal_m"]
        ts, kf, ks = attrs["soil_temperature"], attrs["k_fl"], attrs["k_soil"]
        delta = (t-ts)/(n*m*kf/ks+1-1/(2*n))
        tb, tt = ts+n*m*kf/ks*delta, ts+(n*m*kf/ks+1)*delta
        z, w = grid(1/n, order)
        f = 1.5*z*(2-z)
        temperature = tb+delta*np.minimum(n*z, 1)
        alpha = np.broadcast_to(mean_alpha, (len(z), len(x)))
        ends = np.array([[0, tb], [1.5*u, tt]])
        ae = np.tile(mean_alpha, (2, 1))
    elif family == "cerminara":
        a, chi, phi, zeta = (attrs[k] for k in ("shape_a", "chi", "phi", "zeta"))
        z, w = grid(order=order)
        eta = (1+chi)*z
        p = eta**a*np.exp(-((eta-1)/chi)**2-a*(eta-1))
        f = p/(w@p)
        g = np.exp(-phi*eta**zeta)
        xs = x[:-1].sum()
        # Solve the exact reciprocal-density integral constraint, rather
        # than the generator's ratio of two mass integrals.
        b = 1-rho[-1]*np.sum(x[:-1]/rho[:-1])/xs if xs else 0
        amp = (brentq(lambda amp: w@(1/(1-b*amp*g))-1/(1-b*xs),
                      0, 1, xtol=1e-14) if xs else 0)
        if xs:
            local_mass = amp*g[:, None]*(x[:-1]/xs)
            edge_mass = amp*np.array([1, np.exp(-phi*(1+chi)**zeta)])[:, None]*(x[:-1]/xs)
            local_mass = np.column_stack((local_mass, 1-local_mass.sum(axis=1)))
            edge_mass = np.column_stack((edge_mass, 1-edge_mass.sum(axis=1)))
            alpha = local_mass/rho
            alpha /= alpha.sum(axis=1, keepdims=True)
            ae = edge_mass/rho
            ae /= ae.sum(axis=1, keepdims=True)
        else:
            alpha = np.broadcast_to(mean_alpha, (len(z), len(x)))
            ae = np.tile(mean_alpha, (2, 1))
        temperature = np.full(len(z), t)
        ends = np.array([[0, t], [u*(1+chi)**a*np.exp(-1-a*chi)/(w@p), t]])
    elif family == "keim":
        a = 30*h/attrs["ks"]
        d, decay, norm = keim_concentration(attrs, h, u, t, rho)
        # Independently resolve each exponential scale without truncating the column.
        extra = [16/lam for lam in decay if lam*d > 16]
        z, w = grid(d, order, extra)
        shape = np.log1p(a*np.minimum(z, d))
        f = shape/(w@shape)
        solid = mean_alpha[:-1]*np.exp(-np.minimum(z, d)[:, None]*decay)/norm
        alpha = np.column_stack((solid, 1-solid.sum(axis=1)))
        edge = mean_alpha[:-1]*np.exp(-np.array([0, d])[:, None]*decay)/norm
        ae = np.column_stack((edge, 1-edge.sum(axis=1)))
        temperature = np.full(len(z), t)
        ends = np.array([[0, t], [u*np.log1p(a*d)/(w@shape), t]])
    else:
        raise ValueError(family)
    check(np.min(alpha) >= 0 and np.min(ae) >= 0, "inadmissible reference profile")
    if "max_solid_volume_fraction" in attrs:
        check(np.max(ae[:, :-1].sum(axis=1)) <= attrs["max_solid_volume_fraction"],
              "reference concentration outside domain")
    check(abs(w@f-1)<1e-10 and abs(w@temperature-t)<1e-8, "reference normalization")
    return direct(h, u, rho, cp, w, f, temperature, alpha, ends, ae)


def errors(actual, expected, u, t, x, rho):
    q, flux, ends, ae = actual
    qr, fr, er, ar = expected
    # Compare each nonzero constituent, not just total mass or total flux.
    # An exactly absent constituent uses a total-inventory roundoff scale.
    def relative(a, b, scale):
        return float(np.max(np.abs(a-b)/np.maximum(np.abs(b), np.asarray(scale)*1e-12)))
    present = qr > 0
    c = flux[present]/(u*q[present])
    cr = fr[present]/(u*qr[present])
    alpha = x/rho / np.sum(x/rho)
    return np.array([
        relative(q, qr, np.r_[qr[:3], np.full(len(x), qr[0])]),
        relative(flux, fr, np.r_[fr[:3], np.full(len(x), fr[0])]),
        relative(c, cr, 1),
        np.max(np.abs(ends[:, 0]-er[:, 0]))/u,
        np.max(np.abs(ends[:, 1]-er[:, 1]))/t,
        np.max(np.abs(ae-ar)/np.maximum(np.maximum(ar, alpha), 1e-14)),
    ])


def sample(family, table, i, random, peers):
    attrs = table.attrs
    def coordinate(name, axis, fraction):
        if fraction == 0:
            return float(axis[0])
        if fraction == 1:
            return float(axis[-1])
        log_axis = ((name == "thickness" and attrs.get("log_h", 0)) or
                    (name == "speed" and attrs.get("log_u", 0)))
        if log_axis:
            return float(np.exp(np.log(axis[0])+fraction*(np.log(axis[-1])-np.log(axis[0]))))
        return float(axis[0]+fraction*(axis[-1]-axis[0]))

    coords = {name: coordinate(name, axis, random.uniform(0.001, 0.999))
              for name, axis in table.axes.items()}
    # Include endpoints and near-boundary points as well as interior samples.
    if i < 4:
        fraction = (0, 1, 0.0001, 0.9999)[i]
        coords = {name: coordinate(name, axis, fraction) for name, axis in table.axes.items()}
    if family == "keim" and 4 <= i < 11:
        critical = keim_critical_depth(attrs)
        axis = table.axes["thickness"]
        if axis[0] < critical < axis[-1]:
            offsets = (0., -1e-3, 1e-3, -1e-5, 1e-5, -1e-7, 1e-7)
            span = min(axis[-1]-axis[0], 100*min(critical-axis[0], axis[-1]-critical))
            coords["thickness"] = float(critical+offsets[i-4]*span)
    h = coords.get("thickness", random.uniform(0.1, 20))
    u = coords.get("speed", random.uniform(1, 30))
    t = coords.get("temperature", random.uniform(350, 750))
    r = np.array([0., 1.]) if i % 11 == 0 else random.dirichlet([1., 1.])
    if family == "biagioli":
        rho = np.array([2800., 3000., 2600.])
        xs = 0. if i % 13 == 0 else random.uniform(0.001, 0.6)
        x = np.r_[xs*r, 1-xs]
        cp = np.array([900., 800., 1100.])
    elif family == "cerminara":
        rho_s = np.array([1500., 2500.])
        rc = (1-coords["density_contrast"])/np.sum(r/rho_s)
        rho = np.r_[rho_s, rc]
        t = 101325/(287*rc)
        xs = coords["total_solid_mass_fraction"]
        x = np.r_[xs*r, 1-xs]
        cp = np.array([800., 900., 1000.])
    else:
        rho = np.r_[[attrs["rho_s_1"], attrs["rho_s_2"]],
                    attrs["pressure"]/(attrs["air_gas_constant"]*t)]
        cp = np.array([attrs["cp_s_1"], attrs["cp_s_2"], 1000.])
        # Select a composition that is admissible on every compared table.
        # The same physical samples are then used at all resolutions.
        bounds = np.max([peer.basal_bounds(coords, len(r)) for peer in peers], axis=0)
        fraction = 0 if i % 13 == 0 else (0.99 if i % 7 == 0 else random.uniform(0.02, 0.95))
        # Sample the coupled admissible domain instead of clipping profiles.
        alpha_s = fraction*attrs["max_solid_volume_fraction"]*r/(r@bounds)
        alpha = np.r_[alpha_s, 1-alpha_s.sum()]
        x = alpha*rho
        x /= x.sum()
    return h, u, t, x, rho, cp, coords


def config(fixture, overrides):
    data = fixture.read_text()
    for name, value in overrides.items():
        data, count = re.subn(r"\b"+name+r"\s*=\s*[^,\n/]+", f"{name}={value}", data, count=1)
        check(count == 1, f"missing configuration key {name}")
    return data


# Nested uniform grids on identical domains, followed by adaptive sampling.
# The transition study also includes diagnostic uniform grids.
STUDIES = {
    "biagioli": ("biagioli", {}, ({"n_t": 9}, {"n_t": 17}, {"n_t": 33})),
    "cerminara": ("cerminara", {"x_max": 0.75},
                  ({"n_x": 33, "n_b": 5}, {"n_x": 65, "n_b": 9}, {"n_x": 129, "n_b": 17})),
    "keim_thin": ("keim", {"h_min": 0.1, "h_max": 0.35, "u_min": 12, "u_max": 36,
                           "t_min": 350, "t_max": 750},
                  ({"n_h": 9, "n_u": 9, "n_t": 5}, {"n_h": 17, "n_u": 17, "n_t": 9})),
    "keim_split": ("keim", {"h_min": 0.6, "h_max": 2.4, "u_min": 12, "u_max": 36,
                            "t_min": 350, "t_max": 750},
                   ({"n_h": 17, "n_u": 17, "n_t": 9}, {"n_h": 33, "n_u": 33, "n_t": 17})),
    "keim_transition": ("keim", {"h_min": 0.4, "h_max": 0.6},
                         ({"n_h": 9, "n_u": 5, "n_t": 5}, {"n_h": 65, "n_u": 9, "n_t": 9})),
    # These user-facing examples cover wide axes and a severe coupled corner.
    # No claim is made for the full Cartesian product of their ranges.
    "keim_wide_depth": ("keim", {}, ()),
    "keim_wide_speed": ("keim", {}, ()),
    "keim_wide_stratification": ("keim", {}, ()),
}


def run(generator, fixtures, output):
    output.mkdir(parents=True, exist_ok=True)
    records, samples, comparisons = [], [], []
    source_comparisons = {}

    def write_reports():
        for name, rows in (("summary.csv", records), ("samples.csv", samples), ("comparison.csv", comparisons)):
            if rows:
                with (output/name).open("w", newline="") as stream:
                    writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
                    writer.writeheader()
                    writer.writerows(rows)

    for label, (family, ranges, levels) in STUDIES.items():
        previous = None
        states = None
        uniform_results = []
        generated = []
        for level, resolution in enumerate((*levels, None)):
            adaptive = resolution is None
            stem = output/f"{label}_{level}"
            # The generator's midpoint gate is distinct from the off-grid
            # gate. Coarse tables are intentionally less accurate.
            if adaptive and not levels:
                overrides = {}
            elif adaptive:
                overrides = dict(ranges, **{key: 0 for key in levels[0]},
                                 adaptive=".true.", interpolation_tolerance=ADAPTIVE_TOL)
            else:
                # The transition baseline is diagnostic even when it misses the
                # shared physical error gate; record that rather than claiming success.
                tol = 0.3 if label == "keim_transition" else (0.04 if level == 0 else 0.01)
                overrides = dict(ranges, **resolution, adaptive=".false.", interpolation_tolerance=tol)
            nml, nc = stem.with_suffix(".nml"), stem.with_suffix(".nc")
            fixture = (fixtures/f"{family}.nml" if levels else
                       fixtures.parents[1]/"EXAMPLES"/"EXAMPLE_VERTICAL_PROFILES"/f"{label}.nml")
            nml.write_text(config(fixture, overrides))
            start = perf_counter()
            with stem.with_suffix(".log").open("w") as log:
                subprocess.run([str(generator), str(nml), str(nc)], stdout=log,
                               stderr=subprocess.STDOUT, check=True)
            elapsed = perf_counter()-start
            table = Table(nc)
            check(bool(table.attrs["adaptive_sampling"]) == adaptive, "wrong sampling mode")
            if adaptive:
                check(table.attrs["max_scaled_midpoint_error"] <= ADAPTIVE_TOL, "adaptive midpoint gate")
                if label == "keim_transition":
                    critical = keim_critical_depth(table.attrs)
                    axis = table.axes["thickness"]
                    check(abs(float(table.attrs["transition_depth"])-critical)<1e-12, "wrong transition depth")
                    check(np.min(np.abs(axis-critical))<1e-12, "missing critical thickness node")
                    check(np.max(np.diff(axis))>2*np.min(np.diff(axis)), "transition axis not locally refined")
            generated.append((level, adaptive, nc, elapsed, table))
        peers = [item[-1] for item in generated]
        for level, adaptive, nc, elapsed, table in generated:
            if states is None:
                rng = np.random.default_rng(20261130)
                states = [sample(family, table, i, rng, peers) for i in range(N_SAMPLE)]
                refs = [reference(family, table.attrs, *s[:-1]) for s in states]
                if family == "keim":
                    source_comparisons[label] = check_keim_reference(table.attrs, states)
                elif family == "biagioli":
                    source_comparisons[label] = check_biagioli_reference(table.attrs, states, refs)
                else:
                    source_comparisons[label] = check_cerminara_reference(table.attrs)
                (output/"source_comparison.json").write_text(json.dumps(source_comparisons, indent=2)+"\n")
                print(f"{label} source comparison: {source_comparisons[label]}", flush=True)
                # Check that independent integration error is negligible
                # compared with the table error, including extreme states.
                for s, ref in zip(states, refs):
                    fine = reference(family, table.attrs, *s[:-1], order=512)
                    check(np.max(errors(ref, fine, s[1], s[2], s[3], s[4])) < 2e-7,
                          f"{label}: independent reference quadrature not converged")
            err = []
            envelope_ratios = []
            for i, (s, ref) in enumerate(zip(states, refs)):
                if family == "keim":
                    envelope_ratios.append(check_local_bounds(table, s))
                actual = from_table(table, *s)
                e = errors(actual, ref, s[1], s[2], s[3], s[4])
                check(np.all(np.isfinite(e)), "nonfinite off-grid error")
                err.append(e)
                samples.append(dict(study=label, level=level, adaptive=adaptive, sample=i, h=s[0], speed=s[1],
                                    temperature_mean=s[2], xs=sum(s[3][:-1]),
                                    x1=s[3][0], x2=s[3][1],
                                    **{f"error_{field}": value for field, value in zip(FIELDS, e)}))
            err = np.array(err)
            peak = err.max(axis=0)
            for name, mx, p95, rms in zip(FIELDS, peak, np.quantile(err, .95, axis=0),
                                          np.sqrt(np.mean(err**2, axis=0))):
                records.append(dict(study=label, level=level, adaptive=adaptive, quantity=name, max_error=mx,
                                    p95_error=p95, rms_error=rms, file_bytes=nc.stat().st_size,
                                    generation_seconds=elapsed, points=N_SAMPLE,
                                    axis_counts=json.dumps({k: len(v) for k, v in table.axes.items()}),
                                    midpoint_error=float(table.attrs["max_scaled_midpoint_error"]),
                                    requested_tolerance=float(table.attrs["interpolation_tolerance"]),
                                    refinement_passes=int(table.attrs["refinement_passes"]),
                                    max_basal_envelope_ratio=max(envelope_ratios) if envelope_ratios else ""))
            write_reports()
            print(f"{label} level {level} adaptive={adaptive}: {nc.stat().st_size} bytes, {elapsed:.3f}s, "
                  + ", ".join(f"{k}={e:.3e}" for k, e in zip(FIELDS, peak)), flush=True)
            metrics = dict(level=level, bytes=nc.stat().st_size, seconds=elapsed,
                           max_error=float(np.max(peak)),
                           tensor_nodes=int(np.prod([len(v) for v in table.axes.values()])))
            if adaptive:
                check(metrics["max_error"] <= FINE_LIMIT, f"{label}: adaptive off-grid error above {FINE_LIMIT}")
                candidates = [m for m in uniform_results if m["max_error"] <= FINE_LIMIT]
                best = min(candidates, key=lambda m: m["bytes"]) if candidates else {}
                if levels:
                    comparisons.append(dict(study=label, common_offgrid_limit=FINE_LIMIT,
                                            uniform_meets_limit=bool(best),
                                            **{f"uniform_{k}": best.get(k, "") for k in metrics},
                                            **{f"adaptive_{k}": v for k, v in metrics.items()}))
                write_reports()
            else:
                if label != "keim_transition":
                    if previous is not None:
                        check(np.all(peak <= np.maximum(0.85*previous, 2e-7)),
                              f"{label}: uniform refinement did not reduce non-negligible errors")
                    if level == len(levels)-1:
                        check(metrics["max_error"] <= FINE_LIMIT,
                              f"{label}: fine uniform grid error above {FINE_LIMIT}")
                previous = peak
                uniform_results.append(metrics)
        # Verify generic axis and coupled-domain rejection on the sampled files.
        state = states[-1]
        bad = dict(state[-1])
        key = next(iter(table.axes))
        bad[key] = float(table.axes[key][-1]+1)
        try:
            from_table(table, *state[:-1], bad)
        except ValueError:
            pass
        else:
            raise AssertionError("out-of-domain coordinate was accepted")
        if family == "keim":
            h, u, t, x, rho, cp, coords = state
            try:
                from_table(table, h, u, t, np.array([0.5, 0.5, 0.0]), rho, cp, coords)
            except ValueError:
                pass
            else:
                raise AssertionError("inadmissible coupled composition accepted")

    print("PASS: independent off-grid table accuracy and refinement studies")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("generator", type=Path)
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.generator.resolve(), args.fixtures.resolve(), args.output.resolve())
