#!/usr/bin/env python3
"""Bounded finite-time verification of the current production spatial operator."""
import argparse
import itertools
import json
from pathlib import Path
import sys
import traceback

import numpy as np

from face_reference import advance_faces

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "TEST_LIE_CONVERGENCE"))
import check_convergence as solver_run

sys.path.insert(0, str(HERE.parent / "TEST_SPATIAL_OPERATOR"))
import compare_reference as spatial

kt = spatial.kt
ROUND = 32768 * np.finfo(np.float64).eps
RHO, CP, TEMP, G = 1000., 4180., 300., 9.81
RHO_A = 101325. / (287.05 * TEMP)
FLAGS = tuple(itertools.product((False, True), repeat=2))
CLOSURES = ("liquid", "gas")
EXPECTED_CASES = 90


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def materials(closure, multicomponent=True):
    return dict(gas=closure == "gas", cp_air=1005., r_air=287.05,
                pressure=101325., temperature=TEMP, cp_liquid=CP,
                solid_density=[2500., 1800.] if multicomponent else [],
                solid_cp=[900., 1100.] if multicomponent else [],
                gas_constants=[461.5] if closure == "gas" else [],
                gas_cp=[1850.] if closure == "gas" else [])


def liquid(h, u=0., v=0., temperature=TEMP):
    q = np.zeros(h.shape + (4,))
    q[..., 0] = RHO*h
    q[..., 1] = q[..., 0]*u
    q[..., 2] = q[..., 0]*v
    q[..., 3] = q[..., 0]*CP*temperature
    return q


def properties(closure, fractions, temperature):
    """Independent specific-volume and sensible-heat mixture closures."""
    carrier = 1-fractions.sum(axis=-1)
    cp = fractions[..., :2] @ np.array([900., 1100.])
    volume = fractions[..., :2] @ (1/np.array([2500., 1800.]))
    if closure == "liquid":
        cp += carrier*CP
        volume += carrier/RHO
    else:
        cp += carrier*1005. + fractions[..., 2]*1850.
        volume += (carrier*287.05+fractions[..., 2]*461.5)*temperature/101325.
    return 1/volume, cp, carrier


def composition(closure, profile, neutral=True):
    """Vary composition in the specific-volume nullspace for a material contact."""
    base = np.array([0.15, 0.10] if closure == "liquid" else [0.20, 0.15, 0.05])
    delta = np.zeros_like(base)
    delta[0] = 0.025
    if neutral:
        if closure == "liquid":
            delta[1] = -delta[0]*(1/2500.-1/RHO)/(1/1800.-1/RHO)
        else:
            va = 287.05*TEMP/101325.
            delta[1] = -0.015
            delta[2] = -np.dot(delta[:2], 1/np.array([2500., 1800.])-va)/(
                (461.5-287.05)*TEMP/101325.)
    return base+profile[..., None]*delta, base, delta


def conservative(closure, fractions, h, velocity=0., axis="x"):
    density, cp, _ = properties(closure, fractions, TEMP)
    mass = density*h
    q = np.zeros(fractions.shape[:-1]+(4+fractions.shape[-1],))
    q[..., 0] = mass
    q[..., 1 if axis == "x" else 2] = mass*velocity
    q[..., 3] = mass*cp*TEMP
    q[..., 4:] = mass[..., None]*fractions
    return q


def scales(initial):
    s = np.maximum(1., np.max(np.abs(initial), axis=(0, 1)))
    s[1:3] = s[0]*np.sqrt(G*max(1., s[0]/RHO))
    return s


def field_error(actual, expected, initial, limit):
    error = np.max(np.abs(actual-expected)/scales(initial), axis=tuple(range(actual.ndim-1)))
    require(np.all(np.isfinite(error)) and np.all(error <= limit),
            f"conservative field errors {error.tolist()}, limit {limit:.12g}")
    return error.tolist()


def inventories(q):
    """Mass, sensible energy, each transported constituent and residual carrier."""
    totals = np.sum(q, axis=(0, 1))
    return np.r_[totals[0], totals[3], totals[4:], totals[0]-sum(totals[4:])]


def budget(actual, initial, boundary_mass=0.):
    expected = inventories(initial)
    # Only pure, isothermal liquid cases may supply a boundary correction.
    if boundary_mass:
        require(initial.shape[-1] == 4, "invalid multicomponent boundary correction")
        expected += np.array([boundary_mass, boundary_mass*CP*TEMP, boundary_mass])
    error = np.abs(inventories(actual)-expected)/np.maximum(1., np.abs(inventories(initial)))
    require(np.all(error <= ROUND), f"component/carrier/thermal budget {error.tolist()}")
    return error.tolist()


def admissible(q, closure):
    require(np.isfinite(q).all() and np.min(q[..., 0]) >= 0
            and np.min(q[..., 3]) >= 0, "negative or nonfinite accepted inventory")
    if closure is None:
        require(np.allclose(q[..., 3], q[..., 0]*CP*TEMP, rtol=ROUND, atol=ROUND),
                "isothermal liquid energy inconsistency")
        return
    require(np.all(q[..., 0] > 0), "unexpected dry material contact")
    fractions = q[..., 4:]/q[..., :1]
    _, cp, carrier = properties(closure, fractions, TEMP)
    temperature = q[..., 3]/(q[..., 0]*cp)
    density, _, _ = properties(closure, fractions, temperature)
    require(np.min(fractions) >= -ROUND and np.min(carrier) >= -ROUND,
            "inadmissible component fraction")
    require(np.max(np.abs(temperature/TEMP-1)) <= ROUND,
            "spurious temperature in isothermal material contact")
    solid_volume = np.sum(fractions[..., :2]*density[..., None]/np.array([2500., 1800.]), axis=-1)
    require(np.max(solid_volume) <= 0.64+ROUND, "solid packing violation")


def tag(flags):
    return f"slope-{int(flags[0])}-curvature-{int(flags[1])}"


class Suite:
    def __init__(self, solver, root):
        self.solver, self.root = solver, root
        self.records, self.series = [], []
        self.failures = []

    def case(self, name, initial, vertices, spacing, duration, count, checker,
             flags=(False, False), closure=None, limiter=3, dry=False, adaptive=False):
        record = dict(case=name, shape=list(initial.shape), spacing=spacing,
                      duration=duration, nominal_steps=count, flags=list(flags),
                      closure=closure, limiter=limiter)
        self.records.append(record)
        try:
            settings = dict(model="none", method="EXPLICIT", group=1,
                            spacing=spacing, vertices=vertices, flags=flags,
                            limiter=limiter, materials=materials(closure or "liquid",
                                                               closure is not None))
            results, histories = [], []
            for threads in (1, 4):
                q = solver_run.run(self.solver, self.root, name, initial[None],
                                   duration, count, threads=threads, allow_dry=dry,
                                   adaptive=adaptive, **settings)[0]
                admissible(q, closure)
                results.append(q)
                histories.append(np.load(self.root/name/f"{count:04d}-threads-{threads}"/
                                         "accepted_steps.npy"))
            require(np.array_equal(results[0], results[1]), "one/four-thread output mismatch")
            require(np.array_equal(histories[0], histories[1]), "one/four-thread timestep mismatch")
            record["actual_threads"] = [1, 4]
            record["accepted_steps"] = len(histories[0])
            record["maximum_dt_over_cfl"] = float(np.max(histories[0][:, 3]/histories[0][:, 2]))
            require(record["maximum_dt_over_cfl"] <= 1+ROUND, "accepted step exceeds CFL")
            record.update(checker(results[0], histories[0][:, 3]))
            record["status"] = "pass"
            print("PASS:", name, json.dumps(record), flush=True)
            return results[0], record
        except Exception as exc:
            record.update(status="fail", error=str(exc))
            self.failures.append(name)
            print("FAIL:", name, flush=True)
            traceback.print_exc()
            return None, record

    def refinement(self, name, values, maximum_ratio):
        record = dict(case=name, errors=values, maximum_ratio=maximum_ratio)
        self.series.append(record)
        if any(v is None or not np.isfinite(v) or v <= 0 for v in values):
            record["status"] = "incomplete"
            self.failures.append(name)
            return
        ratios = (np.array(values[1:])/values[:-1]).tolist()
        record["ratios"] = ratios
        record["status"] = "pass" if max(ratios) < maximum_ratio else "fail"
        if record["status"] == "fail":
            self.failures.append(name)
        print("REFINEMENT:", json.dumps(record), flush=True)


def equilibrium_check(initial, steps):
    def check(q, dt):
        return dict(field_errors=field_error(q, initial, initial, ROUND*steps),
                    inventory_errors=budget(q, initial))
    return check


def lakes(suite):
    for bed_name, dimension, flags in itertools.product(
            ("smooth", "one-cell", "parabolic"), (1, 2), FLAGS):
        nx, ny, dx = 32, 24 if dimension == 2 else 1, 0.25
        x, y = np.meshgrid(np.arange(nx+1)*dx, np.arange(ny+1)*dx)
        if dimension == 1:
            y[:] = 0
        if bed_name == "smooth":
            vertices = 1+0.15*np.cos(0.7*x)+0.1*np.sin(0.6*y)
        elif bed_name == "one-cell":
            vertices = 1+1.2*np.clip((x-4)/dx, 0, 1)
            if dimension == 2:
                vertices += 0.8*np.clip((y-3)/dx, 0, 1)
        else:
            vertices = 1+0.03*(x-4)**2
            if dimension == 2:
                vertices += 0.02*(y-3)**2
        initial = liquid(6-kt.VertexBed(vertices).B_center)
        require(np.min(initial[..., 0]) > 0 and np.max(vertices) < 6,
                "lake fixture not fully wet")
        suite.case(f"lake-{bed_name}-{dimension}d-{tag(flags)}", initial, vertices,
                   dx, 0.02, 20, equilibrium_check(initial, 20), flags=flags)


def composition_equilibria(suite):
    for closure, dimension in itertools.product(CLOSURES, (1, 2)):
        nx, ny, dx = 20, 12 if dimension == 2 else 1, 0.5
        x, y = np.meshgrid((np.arange(nx)+0.5)*dx, (np.arange(ny)+0.5)*dx)
        profile = 0.5+0.2*np.sin(0.6*x)+0.2*np.cos(0.7*y)
        for family in ("constant-density", "constant-pressure"):
            fractions, base, _ = composition(closure, profile, family == "constant-density")
            rho, _, _ = properties(closure, fractions, TEMP)
            if family == "constant-density":
                require(np.ptp(rho) <= ROUND*rho.max(), "invalid density nullspace")
                xv, yv = np.meshgrid(np.arange(nx+1)*dx, np.arange(ny+1)*dx)
                vertices = 1+0.1*np.cos(0.4*xv)
                if dimension == 2:
                    vertices += 0.2*np.sin(0.5*yv)
                h = 6-kt.VertexBed(vertices).B_center
                flags_list, limiter = FLAGS, 3
            else:
                vertices = np.zeros((ny+1, nx+1))
                rho0, _, _ = properties(closure, base, TEMP)
                h = np.sqrt((rho0-RHO_A)/(rho-RHO_A))
                pressure = G*(rho-RHO_A)*h*h
                require(np.ptp(h) > 1e-5 and np.ptp(pressure) <= ROUND*pressure.max(),
                        "invalid nonuniform hydrostatic pressure equilibrium")
                flags_list, limiter = [(False, False)], 0
            initial = conservative(closure, fractions, h)
            for flags in flags_list:
                suite.case(f"material-{family}-{closure}-{dimension}d-{tag(flags)}",
                           initial, vertices, dx, 0.02, 20,
                           equilibrium_check(initial, 1), flags=flags, closure=closure, limiter=limiter)


def pulse(nx, shift=0.):
    nodes, weights = np.polynomial.legendre.leggauss(32)
    dx = 480./nx
    x = (np.arange(nx)+0.5)*dx
    distance = (x[:, None]+0.5*dx*nodes-shift-240.)/4.
    value = np.where(np.abs(distance) < 1, np.cos(0.5*np.pi*distance)**4, 0.)
    return 0.5*(value@weights)


def scalar_rhs(value, dx, velocity, sound, limiter=3):
    """Independent central-upwind scalar flux with generalized minmod."""
    slope = np.zeros_like(value)
    if limiter == 3:
        a, b = value[2:]-value[1:-1], value[1:-1]-value[:-2]
        c = 0.5*(value[2:]-value[:-2])
        slope[1:-1] = np.where((a*b > 0) & (a*c > 0),
                              np.sign(c)*np.minimum(np.abs(c), 1.3*np.minimum(np.abs(a), np.abs(b))), 0)
    minus, plus = value-0.5*slope, value+0.5*slope
    left, right = np.r_[minus[0], plus], np.r_[minus, plus[-1]]
    ap, am = max(0, velocity+sound), min(0, velocity-sound)
    flux = (ap*velocity*left-am*velocity*right+ap*am*(right-left))/(ap-am)
    return -np.diff(flux)/dx


def contacts(suite):
    for closure, axis, sign in itertools.product(CLOSURES, ("x", "y"), (-1, 1)):
        errors = []
        for n in ((480, 960, 1920) if axis == "x" else (960,)):
            dx = 480./n
            coordinates = (np.arange(n)+0.5)*dx
            profile = pulse(n)
            fractions, base, delta = composition(closure, profile)
            rho0, _, _ = properties(closure, base, TEMP)
            sound = np.sqrt(G*(1-RHO_A/rho0))
            rise = np.clip((coordinates-110)/5, 0, 1)
            fall = np.clip((370-coordinates)/5, 0, 1)
            velocity = sign*(rise*rise*(3-2*rise))*(fall*fall*(3-2*fall))
            steps = round(0.1/(0.02*dx))
            interior = (coordinates >= 232) & (coordinates <= 248)
            inside, nonuniform = np.flatnonzero(interior), np.flatnonzero(np.abs(velocity) != 1)
            moving = np.flatnonzero(velocity != 0)
            require(np.min(np.abs(inside[:, None]-nonuniform[None, :])) > 4*steps+1
                    and min(moving[0], n-1-moving[-1]) > 4*steps+1,
                    "contact isolation from boundary or velocity transition failed")
            layout = (lambda a: a[None]) if axis == "x" else (lambda a: a[:, None])
            initial = conservative(closure, layout(fractions), np.ones(layout(velocity).shape),
                                   layout(velocity), axis)
            ny, nx = initial.shape[:2]

            def check(q, dt):
                expected_profile = profile.copy()
                for step in dt:
                    expected_profile += step*scalar_rhs(expected_profile, dx, sign, sound)
                ys, _, _ = composition(closure, layout(expected_profile))
                expected = conservative(closure, ys, np.ones(layout(profile).shape), sign, axis)
                mask = layout(interior)
                errors = field_error(q[mask], expected[mask], initial, ROUND*len(dt))
                observed = ((q[..., 4]/q[..., 0]-base[0])/delta[0]).ravel()
                exact = pulse(n, sign*0.1)
                l1 = float(np.mean(np.abs(observed[interior]-exact[interior])))
                linf = float(np.max(np.abs(observed[interior]-exact[interior])))
                require(l1 <= 0.1 and linf <= 0.3, "analytic contact error exceeds original bound")
                centroid = float(np.sum(coordinates*observed)/np.sum(observed)
                                 - np.sum(coordinates*profile)/np.sum(profile))
                require(sign*centroid > 0, "contact did not move in prescribed direction")
                require(np.min(observed) >= -ROUND and np.max(observed) <= np.max(profile)+ROUND,
                        "material contact violates profile bounds")
                return dict(field_errors=errors, inventory_errors=budget(q, initial),
                            analytic_L1=l1, analytic_Linf=linf, centroid_displacement=centroid)

            name = f"contact-{closure}-{axis}-sign-{sign}-n-{n}"
            _, record = suite.case(name, initial, np.zeros((ny+1, nx+1)), dx, 0.1, steps,
                                   check, closure=closure)
            errors.append(record.get("analytic_L1"))
        if axis == "x":
            suite.refinement(f"contact-{closure}-sign-{sign}", errors, 0.9)


def spatial_reference(initial, vertices, spacing, flags, closed=True, extra=None):
    """Independent current Euler/Lie spatial trajectory on the accepted time grid."""
    def check(q, dt):
        ny, nx = initial.shape[:2]
        dx, dy = spacing if nx > 1 else 1., spacing if ny > 1 else 1.
        params = kt.Parameters(rho_a=RHO_A, eps_sing=min(dx**4, dy**4, 1.e-10),
                               slope_correction=flags[0], curvature_term=flags[1])
        q0 = np.zeros_like(initial)
        q0[..., :3] = initial[..., :3]
        # The conservative fixture is written at binary64 round-trip precision.
        # These fixtures use one uniform layer, a fixed bed, no inlets and group 0.
        # With slope correction off, curvature remains a cell Hessian source.
        if params.slope_correction and params.curvature_term:
            expected, minimum, flux = advance_faces(kt, q0, vertices, dx, dy, dt, params)
        else:
            expected, minimum, flux = kt.advance(q0, vertices, dx, dy, dt, params,
                                                 return_diagnostics=True)
        reference = expected.copy()
        reference[..., 3] = reference[..., 0]*CP*TEMP
        require(minimum >= -ROUND, "negative independent reference depth")
        limit = ROUND*len(dt)
        mass_transfer = flux["boundary_mass_transfer"]/(dx*dy)
        if closed:
            require(abs(mass_transfer) <= ROUND*np.sum(initial[..., 0]),
                    "reference flux reached nominally closed boundary")
        record = dict(field_errors=field_error(q, reference, initial, limit),
                      inventory_errors=budget(q, initial, 0. if closed else mass_transfer),
                      reference_minimum_depth=float(minimum),
                      reference_boundary_mass=float(mass_transfer))
        if extra is not None:
            record.update(extra(q))
        return record
    return check


def ritter_means(nx, time):
    c = np.sqrt(G*(1-RHO_A/RHO))
    left = np.linspace(0, 20, nx+1)[:-1]-10
    right = left+20/nx
    a = np.maximum(left, -c*time)
    b = np.maximum(a, np.minimum(right, 2*c*time))
    wet_left = np.maximum(0, np.minimum(right, -c*time)-left)
    def fh(x):
        return (4*c*c*x-2*c*x*x/time+x**3/(3*time*time))/(9*c*c)
    def fm(x):
        return (4*c**3*x-c*x**3/time**2+x**4/(4*time**3))*2/(27*c*c)
    return (wet_left+fh(b)-fh(a))/(20/nx), (fm(b)-fm(a))/(20/nx)


def ritter(suite):
    errors = []
    for nx in (40, 80, 160):
        dx = 20./nx
        x = (np.arange(nx)+0.5)*dx
        initial = liquid((x < 10)[None].astype(float))
        vertices = np.zeros((2, nx+1))
        count = round(0.2/(0.01*dx))
        def extra(q):
            h, hu = ritter_means(nx, 0.2)
            l1 = float(np.mean(np.abs(q[0, :, 0]/RHO-h)))
            lm = float(np.mean(np.abs(q[0, :, 1]/RHO-hu))/np.sqrt(G))
            require(l1 <= 0.12 and lm <= 0.15, "Ritter analytic error exceeds original bounds")
            return dict(analytic_L1=l1, analytic_momentum_L1=lm)
        _, record = suite.case(f"ritter-n-{nx}", initial, vertices, dx, 0.2, count,
                               spatial_reference(initial, vertices, dx, (False, False), extra=extra),
                               dry=True, adaptive=True)
        errors.append(record.get("analytic_L1"))
    suite.refinement("ritter", errors, 0.9)


def excavation(suite):
    nx, dx = 60, 0.5
    x = np.arange(nx+1)*dx
    weight = np.clip(np.minimum((x-10)/dx, (20-x)/dx), 0, 1)
    vertices = np.tile(10-np.tan(np.deg2rad(10))*x-2*weight, (2, 1))
    initial = liquid((weight[:-1]+weight[1:])[None])
    uphill = (np.arange(nx)+0.5)*dx < 10
    def extra(q):
        leak = float(np.sum(q[0, uphill, 0])/np.sum(initial[..., 0]))
        require(leak <= ROUND and q[..., 1].sum() > 0,
                f"uphill leakage or no downslope acceleration: {leak}")
        return dict(relative_uphill_mass=leak)
    for flags in FLAGS:
        suite.case(f"excavation-1d-{tag(flags)}", initial, vertices, dx, 0.01, 100,
                   spatial_reference(initial, vertices, dx, flags, extra=extra),
                   flags=flags, dry=True, adaptive=True)


def rotate(q):
    result = np.rot90(q, axes=(0, 1)).copy()
    mx = result[..., 1].copy()
    result[..., 1] = result[..., 2]
    result[..., 2] = -mx
    return result


def dynamic(suite):
    # Reuse the seeded local fixtures; the public solver uses square cells.
    # The existing local spatial driver still covers rectangular cells.
    dx = 0.75
    for name in ("dynamic_rough", "dynamic_drainage", "dynamic_compact", "inclined_compact"):
        vertices, _, q = spatial.fixture("dynamic_compact" if name == "inclined_compact" else name)
        if name == "inclined_compact":
            x, y = np.meshgrid(np.arange(spatial.NX+1), np.arange(spatial.NY+1))
            envelope = np.clip((np.minimum(x, spatial.NX-x)-4)/2, 0, 1)
            envelope *= np.clip((np.minimum(y, spatial.NY-y)-4)/2, 0, 1)
            vertices = vertices+envelope*(-0.15*x*dx+0.08*y*dx)
        # The DEM reader clips negative elevations. A constant datum shift
        # preserves the physical depth and slope while avoiding that clipping.
        vertices = np.pad(vertices+max(0., 1-vertices.min()), 12, mode="edge")
        q = np.pad(q, ((12, 12), (12, 12), (0, 0)), mode="edge")
        initial = q.copy()
        initial[..., 3] = initial[..., 0]*CP*TEMP
        for flags in ((False, False), (True, False)):
            suite.case(f"{name}-{tag(flags)}", initial, vertices, dx, 0.02, 10,
                       spatial_reference(initial, vertices, dx, flags), flags=flags,
                       dry=True, adaptive=True)

    dx = 0.5
    x, y = np.meshgrid(np.arange(25)*dx-6, np.arange(25)*dx-6)
    collar = np.clip((5-np.abs(x))/2, 0, 1)*np.clip((5-np.abs(y))/2, 0, 1)
    vertices = 1+collar*(0.02*x*y+0.015*x*x+0.01*y*y)
    xc, yc = np.meshgrid((np.arange(24)+0.5)*dx-6, (np.arange(24)+0.5)*dx-6)
    support = np.clip((4-np.abs(xc))/2, 0, 1)*np.clip((4-np.abs(yc))/2, 0, 1)
    h = 3-kt.VertexBed(vertices).B_center
    vertices = np.pad(vertices, 12, mode="edge")
    results = {}
    for flags, rest in itertools.product(FLAGS, (False, True)):
        initial = liquid(h, 0 if rest else 0.5*support, 0 if rest else 0.4*support)
        initial = np.pad(initial, ((12, 12), (12, 12), (0, 0)), mode="edge")
        checker = equilibrium_check(initial, 1) if rest else spatial_reference(initial, vertices, dx, flags)
        q, _ = suite.case(f"mixed-{'lake' if rest else 'flow'}-{tag(flags)}",
                          initial, vertices, dx, 0.02, 10, checker, flags=flags, adaptive=True)
        if not rest:
            results[flags] = q
    for slope in (False, True):
        label = f"mixed-curvature-differential-slope-{int(slope)}"
        a, b = results[slope, False], results[slope, True]
        differential = None if a is None or b is None else float(np.max(np.abs(a-b)/scales(initial)))
        passed = differential is not None and differential >= 1.e-8
        suite.series.append(dict(case=label, differential=differential,
                                 status="pass" if passed else "fail"))
        if not passed:
            suite.failures.append(label)


def ramps(suite):
    nx, dx = 24, 0.5
    x, y = np.meshgrid(np.arange(nx+1)*dx-6, np.arange(nx+1)*dx-6)
    xc, yc = np.meshgrid((np.arange(nx)+0.5)*dx-6, (np.arange(nx)+0.5)*dx-6)
    flags = (False, False)
    for angle in (0, 45):
        theta = np.deg2rad(angle)
        vertices = 0.4*np.clip((x*np.cos(theta)+y*np.sin(theta))/dx+0.5, 0, 1)
        h = np.maximum(0, 1-(xc*xc+yc*yc)/2.5**2)*(1-kt.VertexBed(vertices).B_center)
        initial = liquid(h, 0.2, 0.1)
        first = None
        for turn in (0, 1):
            v = vertices if turn == 0 else np.rot90(vertices).copy()
            q0 = initial if turn == 0 else rotate(initial)
            def extra(q):
                if turn == 0:
                    return {}
                require(first is not None, "missing unrotated trajectory")
                return dict(rotation_errors=field_error(q, rotate(first), q0, ROUND*10))
            actual, _ = suite.case(f"ramp-angle-{angle}-turn-{turn}", q0, v, dx, 0.02, 10,
                                   spatial_reference(q0, v, dx, flags, extra=extra),
                                   dry=True, adaptive=True)
            if turn == 0:
                first = actual


def fourfold(q, length):
    ny, nx = q.shape[:2]
    x, y = np.meshgrid((np.arange(nx)+0.5)*length/nx-length/2,
                       (np.arange(ny)+0.5)*length/ny-length/2)
    h = q[..., 0]/RHO
    den = np.sum(h*(x*x+y*y)**2)
    require(den > 0, "empty circular support")
    return float(np.sum(h*(x**4-6*x*x*y*y+y**4))/den)


def circular(suite):
    values = []
    flags = (False, False)
    for nx in (24, 48, 72):
        dx = 12./nx
        x, y = np.meshgrid((np.arange(nx)+0.5)*dx-6, (np.arange(nx)+0.5)*dx-6)
        initial = liquid(0.5*np.maximum(0, 1-(x*x+y*y)/2.5**2)**2)
        vertices = np.zeros((nx+1, nx+1))
        def extra(q):
            before, after = fourfold(initial, 12), fourfold(q, 12)
            require(abs(after) <= 0.04, "absolute circular anisotropy exceeds original bound")
            return dict(rotation_errors=field_error(q, rotate(q), initial, ROUND*20),
                        initial_fourfold=before, final_fourfold=after,
                        evolution_anisotropy=abs(after-before))
        _, record = suite.case(f"circular-n-{nx}", initial, vertices, dx, 0.1, 20,
                               spatial_reference(initial, vertices, dx, flags, extra=extra),
                               dry=True, adaptive=True)
        values.append(record.get("evolution_anisotropy"))
    ratio = None if any(v is None for v in values) or values[0] == 0 else values[-1]/values[0]
    passed = ratio is not None and ratio <= 1.
    suite.series.append(dict(case="circular-evolution", anisotropies=values,
                             finest_over_coarsest=ratio, status="pass" if passed else "fail"))
    if not passed:
        suite.failures.append("circular-evolution")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--solver", required=True, type=Path)
    parser.add_argument("--workdir", required=True, type=Path)
    args = parser.parse_args()
    root = args.workdir.resolve()
    root.mkdir(parents=True, exist_ok=True)
    suite = Suite(args.solver.resolve(), root)
    try:
        for family in (lakes, composition_equilibria, contacts, ritter, excavation, dynamic, ramps, circular):
            try:
                family(suite)
            except Exception:
                suite.failures.append(family.__name__)
                traceback.print_exc()
        require(len(suite.records) == EXPECTED_CASES, f"case inventory: {len(suite.records)} != {EXPECTED_CASES}")
        require(not suite.failures, "failed spatial cases or refinements: "+", ".join(suite.failures))
    finally:
        (root/"evidence.json").write_text(json.dumps(dict(expected_cases=EXPECTED_CASES,
            actual_cases=len(suite.records), cases=suite.records, refinements=suite.series,
            failures=suite.failures), indent=2, allow_nan=False)+"\n")
    print(f"PASS: {EXPECTED_CASES} finite-time spatial cases, actual 1/4 threads", flush=True)


if __name__ == "__main__":
    main()
