"""dyn.py force model with Find_Orb-style non-gravitational terms.

Earth GM + J2 (optionally J3, J4), Moon and Sun from DE440, and A1/A2/A3 accelerations in the
heliocentric R-T-N frame, scaled as (1 AU / r_sun)^2, exactly as Find_Orb defines them:
R = Sun -> object, N = r_helio x v_helio, T = N x R.  A in km/s^2; A1 alone is a cannonball SRP
(A1 = 4.56e-9 * AMR[m^2/kg]).  State km, km/s, J2000; time JD TT.
"""
import numpy as np
from scipy.integrate import solve_ivp
import dyn
from dyn import GM_E, GM_M, GM_S, RE, J2, AU, moon_geo, sun_geo, elements

J3, J4 = -2.5327e-6, -1.6196e-6
AUD2 = AU / 86400.0**2          # 1 AU/day^2 in km/s^2
P_SRP = dyn.P_SRP


def accel(jd, r, v, A, zonal=2):
    rm, _ = moon_geo(jd)
    rs, vs = sun_geo(jd)
    sh = (3,) + (1,) * (r.ndim - 1)
    rm, rs, vs = rm.reshape(sh), rs.reshape(sh), vs.reshape(sh)
    rn = np.sqrt((r * r).sum(0))
    a = -GM_E * r / rn**3
    if zonal >= 2:
        s = r[2] / rn
        k = 1.5 * J2 * GM_E * RE**2 / rn**5
        a = a + k * r * np.stack([5 * s * s - 1, 5 * s * s - 1, 5 * s * s - 3])
    if zonal >= 3:
        s = r[2] / rn
        k3 = 0.5 * J3 * GM_E * RE**3 / rn**5
        axy = k3 * 5 * (7 * s**3 - 3 * s) / rn
        az = k3 * (35 * s**4 - 30 * s * s + 3)
        k4 = 0.625 * J4 * GM_E * RE**4 / rn**7
        bxy = k4 * (3 - 42 * s * s + 63 * s**4)
        bz = k4 * (15 - 70 * s * s + 63 * s**4)
        a = a + np.stack([r[0] * (axy + bxy), r[1] * (axy + bxy), az + r[2] * bz])
    for rb, gm in ((rm, GM_M), (rs, GM_S)):
        d = rb - r
        dn = np.sqrt((d * d).sum(0))
        bn = np.sqrt((rb * rb).sum(0))
        a = a + gm * (d / dn**3 - rb / bn**3)
    if np.any(A):
        d = r - rs
        w = v - vs
        dn = np.sqrt((d * d).sum(0))
        R = d / dn
        N = np.cross(d, w, axis=0)
        N = N / np.sqrt((N * N).sum(0))
        T = np.cross(N, R, axis=0)
        a = a + (AU / dn) ** 2 * (A[0] * R + A[1] * T + A[2] * N)
    return a


def rhs(tau, y, A, jd0, zonal):
    n = y.size // 6
    s = y.reshape(6, n)
    if A.shape[0] == 6:                 # A1..A3 at jd0 plus their rates per year (linear drift)
        A = A[:3] + A[3:] * (tau / 365.25)
    a = accel(jd0 + tau, s[:3], s[3:], A, zonal)
    return np.vstack([s[3:] * 86400.0, a * 86400.0]).ravel()


def propagate(jd0, y0, jd_eval, A=0.0, zonal=2, rtol=1e-12, atol=1e-7, dense=False):
    """y0 (6,) or (6,N); A scalar/(3,)/(3,N) km/s^2; jd_eval monotonic away from jd0.
    A (6,)/(6,N) = A1..A3 at jd0 followed by their rates in km/s^2 per year (linear drift about jd0).
    Returns (T,6) or (T,6,N).  A scalar means A1 only."""
    y0 = np.asarray(y0, float)
    yy = y0.reshape(6, -1)
    A = np.asarray(A, float)
    if A.ndim == 0:
        A = np.array([A, 0.0, 0.0])
    nA = 6 if A.shape[0] == 6 else 3
    A = np.broadcast_to(A.reshape(nA, -1), (nA, yy.shape[1])).copy()
    tau = np.asarray(jd_eval, float) - jd0
    tend = tau[-1] if tau[-1] != 0 else 1e-9
    sol = solve_ivp(rhs, (0.0, tend), yy.ravel(), method="DOP853", t_eval=tau, rtol=rtol, atol=atol,
                    args=(A, jd0, zonal), dense_output=dense)
    if sol.status != 0 or sol.y.shape[1] != len(tau):
        raise RuntimeError(f"integration failed: {sol.message}")
    out = sol.y.reshape(6, yy.shape[1], -1)
    out = np.moveaxis(out, -1, 0) if y0.ndim == 2 else out[:, 0, :].T
    return (out, sol) if dense else out


def prop_both(jd0, y0, jd, A=0.0, *a, **kw):
    """Like propagate, but jd (sorted) may straddle jd0."""
    jd_all = np.asarray(jd, float)
    jd, inv = np.unique(jd_all, return_inverse=True)          # repeated epochs (simultaneous stations) once
    if len(jd) != len(jd_all) or np.any(np.diff(jd_all) < 0):
        return prop_both(jd0, y0, jd, A, *a, **kw)[inv]
    y0 = np.asarray(y0, float)
    shape = (len(jd), 6) + ((y0.shape[1],) if y0.ndim == 2 else ())
    out = np.empty(shape)
    fw = jd >= jd0
    for mask, fwd in ((fw, True), (~fw, False)):
        if not mask.any():
            continue
        t = jd[mask] if fwd else jd[mask][::-1]
        pad = t[0] != jd0
        res = propagate(jd0, y0, np.concatenate([[jd0], t]) if pad else t, A, *a, **kw)
        res = res[1:] if pad else res
        out[mask] = res if fwd else res[::-1]
    return out


def kep_to_state(a, e, i, node, peri, M, mu=GM_E):
    i, node, peri, M = np.radians([i, node, peri, M])
    E = M
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    p = a * (1 - e * e)
    rr = p / (1 + e * np.cos(nu))
    rp = rr * np.array([np.cos(nu), np.sin(nu), 0.0])
    vp = np.sqrt(mu / p) * np.array([-np.sin(nu), e + np.cos(nu), 0.0])
    cO, sO, cw, sw, ci, si = np.cos(node), np.sin(node), np.cos(peri), np.sin(peri), np.cos(i), np.sin(i)
    Rm = np.array([[cO * cw - sO * sw * ci, -cO * sw - sO * cw * ci, sO * si],
                   [sO * cw + cO * sw * ci, -sO * sw + cO * cw * ci, -cO * si],
                   [sw * si, cw * si, ci]])
    return np.concatenate([Rm @ rp, Rm @ vp])
