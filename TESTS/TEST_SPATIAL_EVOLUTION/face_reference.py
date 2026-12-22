"""Independent tangent-plane projection for fixed-bed, single-layer group-0 fixtures."""
from dataclasses import replace

import numpy as np


def normals(kt, vertices, dx, dy):
    """Build unit normals with the same two-cell boundary extension as the KT bed."""
    bed = kt.geometry.build_slope_geometry_2d(kt.VertexBed(vertices), dx, dy)
    n = np.stack((-bed.Bx_center, -bed.By_center, np.ones_like(bed.Bx_center)), axis=-1)
    if n.shape[1] >= 5:
        n[:, :2], n[:, -2:] = n[:, 2:3], n[:, -3:-2]
    if n.shape[0] >= 5:
        n[:2], n[-2:] = n[2:3], n[-3:-2]
    return n / np.linalg.norm(n, axis=-1, keepdims=True)


def projection_change(velocity, normal):
    """Horizontal part of (I - n n^T) velocity minus velocity."""
    return -normal[..., :2] * np.sum(normal * velocity, axis=-1, keepdims=True)


def face_rate(kt, q, params, n, diagnostics, dx, dy):
    """Transport lifted velocities to adjacent tangent planes on internal faces."""
    h, u, v, _ = kt.primitive(q, params)
    wet = h > params.dry_h_tol
    w = -(n[..., 0]*u + n[..., 1]*v)/n[..., 2]
    velocity = np.where(wet[..., None], np.stack((u, v, w), axis=-1), 0.)
    rate = np.zeros_like(q[..., 1:3])
    for key, axis, spacing in [('x', 1, dx), ('y', 0, dy)]:
        if key not in diagnostics:
            continue
        flux = np.moveaxis(diagnostics[key]['mass_flux'], axis, 0)[1:-1]
        active, tangent, normal, out = (np.moveaxis(a, axis, 0) for a in (wet, velocity, n, rate))
        pair = active[:-1] & active[1:]
        forward = np.where(pair, flux/2, np.maximum(flux, 0.))
        backward = np.where(pair, -flux/2, np.maximum(-flux, 0.))
        out[1:] += (forward/spacing)[..., None]*projection_change(tangent[:-1], normal[1:])
        out[:-1] += (backward/spacing)[..., None]*projection_change(tangent[1:], normal[:-1])
    return rate


def advance_faces(kt, initial, vertices, dx, dy, steps, params):
    """Add projected momentum to the unmodified pressure/transport step exactly once."""
    assert params.slope_correction and params.curvature_term
    base = replace(params, curvature_term=False)
    n = normals(kt, vertices, dx, dy)
    q = initial.copy()
    minimum = float(np.min(q[..., 0]/params.rho_c))
    transfer = 0.
    for dt in steps:
        rhs, diag = kt.rhs(q, vertices, dx, dy, base, return_diagnostics=True)
        rhs[..., 1:3] += face_rate(kt, q, base, n, diag, dx, dy)
        for key, axis, width in [('x', 1, dy), ('y', 0, dx)]:
            if key in diag:
                flux = np.moveaxis(diag[key]['mass_flux'], axis, 0)
                transfer += dt*width*(flux[0].sum()-flux[-1].sum())
        q += dt*rhs
        if not np.all(np.isfinite(q)) or np.min(q[..., 0]) < -np.finfo(float).eps:
            raise AssertionError('negative/nonfinite projected reference state')
        depth = (q[..., 0]-q[..., 3])/params.rho_c + q[..., 3]/params.rho_s
        minimum = min(minimum, float(np.min(depth)))
    return q, minimum, dict(boundary_mass_transfer=transfer)
