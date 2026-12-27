"""Experimental reciprocal-space atomic deformation model and F² refinement."""

import gemmi
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import least_squares
from scipy.special import sph_harm_y


def angular(q, limit):
    # Fourier transform of normalized Slater radial functions r^l exp(-a r).
    r = np.linalg.norm(q, axis=1)
    theta = np.arccos(np.clip(q[:, 2] / r, -1, 1))
    phi = np.arctan2(q[:, 1], q[:, 0])
    x = 2 * np.pi * r / 4.0
    cols = []
    for l in range(limit + 1):
        radial = (1j**l) * 2 ** (l + 1) / (l + 2) * x**l / (1 + x * x) ** (l + 2)
        for k in range(l + 1):
            y = sph_harm_y(l, k, theta, phi) * np.sqrt(4 * np.pi * (2 if k else 1))
            cols.append(radial * y.real)
            if k:
                cols.append(radial * y.imag)
    return np.column_stack(cols)


def components(model, h):
    rot = model.ops[:, :3, :3]
    local = h @ rot
    q = local @ model.b
    shift = h @ model.ops[:, :3, 3].T
    return q, shift.T


def basis_terms(m, h):
    q, _ = components(m, h)
    radii = np.sum(q[0] ** 2, axis=1) / 4
    reference = {}
    for sym in set(m.symbols):
        atom = gemmi.Element(sym)
        f = atom.it92
        reference[sym] = (
            np.array([f.calculate_sf(float(v)) for v in radii])
            * atom.atomic_number
            / f.calculate_sf(0.0)
        )
    harmonics = np.stack(
        [
            angular(vec, 4 if len(reference) > 1 or "H" not in reference else 2)
            for vec in q
        ]
    )
    for sym in m.symbols:
        yield reference[sym], harmonics[:, :, : 9 if sym == "H" else 25]


def phase(q, shift, xyz):
    return np.exp(2j * np.pi * (np.einsum("ghi,i->gh", q, xyz) + shift))


def fit(m, h, target, ridge=1e-4):
    q, shift = components(m, h)
    reference = np.zeros(len(h), complex)
    columns = []
    offsets = []
    for x, (f, y) in zip(m.x, basis_terms(m, h)):
        ph = phase(q, shift, m.a @ x)
        reference += ph.sum(axis=0) * f
        offsets.append(sum(c.shape[1] for c in columns))
        columns.append(np.einsum("gh,ghp->hp", ph, y))
    design = np.column_stack(columns)
    # Neutral cell: eliminate the sum of the deformation monopoles.
    constraint = np.zeros((1, design.shape[1]))
    constraint[0, offsets] = 1
    space = null_space(constraint)
    matrix = np.vstack([design.real, design.imag]) @ space
    residual = target - reference
    rhs = np.r_[residual.real, residual.imag]
    reg = np.sqrt(ridge) * np.eye(space.shape[1])
    coef = (
        space
        @ np.linalg.lstsq(
            np.vstack([matrix, reg]), np.r_[rhs, np.zeros(len(reg))], rcond=None
        )[0]
    )
    prediction = reference + design @ coef
    mismatch = np.linalg.norm(prediction - target) / max(
        np.linalg.norm(target), 1.0e-12
    )
    return np.split(coef, offsets[1:]), prediction, float(mismatch)


def scattering(m, h, params):
    return np.stack(
        [
            f + angular_terms @ coeff
            for (f, angular_terms), coeff in zip(basis_terms(m, h), params)
        ]
    )


def amplitudes(q, shift, atom_f, xyz, u):
    total = np.zeros(q.shape[1], complex)
    for f, r, t in zip(atom_f, xyz, u):
        dw = np.exp(-2 * np.pi**2 * np.einsum("ghi,ij,ghj->gh", q, t, q))
        total += np.sum(f * phase(q, shift, r) * dw, axis=0)
    return total


def refine(
    m,
    h,
    obs,
    sigma,
    params,
    log,
    *,
    direct=None,
    wavelength=None,
    weighting="sigma",
    details=None,
):
    q, shift = components(m, h)
    atom_f = scattering(m, h, params) if direct is None else direct
    if weighting == "unit":
        sigma = np.ones_like(sigma)
    elif weighting == "poisson":
        sigma = np.sqrt(np.maximum(obs, 1.0))
    elif weighting != "sigma":
        raise ValueError("Unknown weighting model")
    ext = wavelength is not None
    xext = 0.0
    factor = 0.0
    if ext:
        sine = wavelength * np.linalg.norm(q[0], axis=1) / 2
        if not np.all((sine > 0) & (sine < 1)):
            raise ValueError("Check wavelength against measured resolution")
        factor = 0.001 * wavelength**3 / (2 * sine * np.sqrt(1 - sine**2))
    xyz = m.x @ m.a.T
    u = m.u.copy()
    # Fix only translations allowed by the point group, at a heavy site if possible.
    anchor = next((i for i, s in enumerate(m.symbols) if s != "H"), 0)
    rotations = m.a @ m.ops[:, :3, :3] @ m.b
    free = (
        null_space((rotations - np.eye(3)).reshape(-1, 3), rcond=1e-9)
        if len(rotations) > 1
        else np.eye(3)
    )
    complement = null_space(free.T)
    initial = np.abs(amplitudes(q, shift, atom_f, xyz, u)) ** 2
    scale = (
        (obs / sigma) @ (initial / sigma) / max(np.sum((initial / sigma) ** 2), 1e-16)
    )
    if not scale > 0:
        raise ValueError("Nonpositive initial intensity scale")
    for stage in range(3):
        if stage == 0 and set(m.symbols) == {"H"}:
            continue
        mapping = []
        start = [np.log(scale)]
        lo = [-40.0]
        hi = [40.0]
        for i, s in enumerate(m.symbols):
            if s == "H" and stage == 0:
                continue
            directions = complement if i == anchor else np.eye(3)
            width = directions.shape[1]
            iso = s == "H" and stage == 1
            first = len(start)
            start.extend([0.0] * width)
            lo.extend([-0.15] * width)
            hi.extend([0.15] * width)
            if iso:
                start.append(np.trace(u[i]) / 3)
                lo.append(1e-6)
                hi.append(1.0)
            else:
                chol = np.linalg.cholesky(u[i])
                start.extend(chol[np.tril_indices(3)])
                lo.extend([1e-4, -1, 1e-4, -1, -1, 1e-4])
                hi.extend([1.0] * 6)
            mapping.append((i, directions, first, iso))
        if ext:
            start.append(xext)
            lo.append(0.0)
            hi.append(np.inf)
        if len(h) <= len(start):
            raise ValueError(
                "Insufficient experimental reflections for the selected ADPs."
            )

        def unpack(v, xyz=xyz, u=u, mapping=mapping):
            r, t = xyz.copy(), u.copy()
            for i, dirs, first, iso in mapping:
                k = first + dirs.shape[1]
                r[i] += dirs @ v[first:k]
                if iso:
                    t[i] = np.eye(3) * v[k]
                else:
                    l = np.zeros((3, 3))
                    l[np.tril_indices(3)] = v[k : k + 6]
                    t[i] = l @ l.T
            return r, t

        def objective(v):
            f = amplitudes(q, shift, atom_f, *unpack(v))
            raw = abs(f) ** 2
            return (
                np.exp(v[0]) * raw / np.sqrt(1 + factor * v[-1] * raw) - obs
            ) / sigma

        def jacobian(v, mapping=mapping):
            # dI = 2 scale Re(conj(F) dF). The independent ADP coordinates
            # are entries of the lower triangular factor L with U = L L^T.
            r, t = unpack(v)
            full = amplitudes(q, shift, atom_f, r, t)
            scale = np.exp(v[0])
            jac = np.empty((len(h), len(v)))
            jac[:, 0] = scale * abs(full) ** 2 / sigma
            common = 2 * scale * full.conj() / sigma
            if ext:
                raw = abs(full) ** 2
                t_ext = factor * v[-1] * raw
                jac[:, 0] /= np.sqrt(1 + t_ext)
                jac[:, -1] = -0.5 * scale * factor * raw**2 / (1 + t_ext) ** 1.5 / sigma
                common *= (1 + 0.5 * t_ext) / (1 + t_ext) ** 1.5
            for i, dirs, first, iso in mapping:
                k = first + dirs.shape[1]
                dw = np.exp(-2 * np.pi**2 * np.einsum("ghi,ij,ghj->gh", q, t[i], q))
                weighted = common * atom_f[i] * phase(q, shift, r[i]) * dw
                jac[:, first:k] = (
                    -2 * np.pi * np.einsum("gh,ghi->hi", weighted.imag, q) @ dirs
                )
                if iso:
                    jac[:, k] = (
                        -2 * np.pi**2 * np.einsum("gh,ghi,ghi->h", weighted.real, q, q)
                    )
                else:
                    lower = np.zeros((3, 3))
                    lower[np.tril_indices(3)] = v[k : k + 6]
                    deriv = np.einsum("gh,ghi,ghj->hij", weighted.real, q, q @ lower)
                    jac[:, k : k + 6] = -4 * np.pi**2 * deriv[:, *np.tril_indices(3)]
            return jac

        result = least_squares(
            objective, start, jac=jacobian, bounds=(lo, hi), max_nfev=80, x_scale="jac"
        )
        if not result.success:
            raise RuntimeError("Least squares failed: " + result.message)
        if np.any(result.active_mask[:-1] if ext else result.active_mask):
            raise RuntimeError("Parameter at bound. Check model and data.")
        if ext:
            xext = float(result.x[-1])
            log(f"EXTI {xext:.7g}")
        xyz, u = unpack(result.x)
        scale = float(np.exp(result.x[0]))
        log(f"Stage {stage + 1}: {len(start)} parameters, {result.nfev} evaluations")
    fc = amplitudes(q, shift, atom_f, xyz, u)
    correction = scale / np.sqrt(1 + factor * xext * abs(fc) ** 2)
    calc = correction * abs(fc) ** 2
    if details is not None:
        details.update(
            fc=fc,
            fo=np.sqrt(np.maximum(obs, 0) / correction),
            exti=xext if ext else None,
        )
    fo = np.sqrt(np.maximum(obs, 0))
    r1 = float(np.abs(fo - np.sqrt(calc)).sum() / fo.sum())
    m.x = xyz @ m.b.T
    m.u = u
    return calc, scale, r1
