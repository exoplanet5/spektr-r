"""Geocentric cislunar dynamics: Earth (GM + J2) + Moon + Sun (DE440) + SRP.

State in km, km/s, ICRF/J2000 equatorial; time = JD TDT (TDB ~ TT here).
"""
import numpy as np
from jplephem.spk import SPK
from scipy.integrate import solve_ivp

GM_E = 398600.435436
GM_M = 4902.800066
GM_S = 132712440041.93938
RE = 6378.137
J2 = 1.08262668e-3
AU = 149597870.7
P_SRP = 4.56e-9          # N/m^2 -> (kN/m^2) ... solar pressure at 1 AU in km/s^2 per (m^2/kg): 4.56e-6 N/m^2 = 4.56e-9 kN/m^2

_kern = SPK.open("/Users/mickey/JPLDE/de440.bsp")
_emb_moon = _kern[3, 301]
_emb_earth = _kern[3, 399]
_ssb_emb = _kern[0, 3]
_ssb_sun = _kern[0, 10]


def moon_geo(jd):
    """Geocentric Moon position (km) and velocity (km/s); jd scalar or array (TDB)."""
    p1, v1 = _emb_moon.compute_and_differentiate(jd)
    p2, v2 = _emb_earth.compute_and_differentiate(jd)
    return (p1 - p2), (v1 - v2) / 86400.0


def sun_geo(jd):
    p1, v1 = _ssb_sun.compute_and_differentiate(jd)
    p2, v2 = _ssb_emb.compute_and_differentiate(jd)
    p3, v3 = _emb_earth.compute_and_differentiate(jd)
    return (p1 - p2 - p3), (v1 - v2 - v3) / 86400.0


def accel(jd, r, amr=0.0):
    """r shape (3,) or (3,N). amr = Cr*A/m in m^2/kg."""
    rm, _ = moon_geo(jd)
    rs, _ = sun_geo(jd)
    rm = rm.reshape(3, *([1] * (r.ndim - 1)))
    rs = rs.reshape(3, *([1] * (r.ndim - 1)))
    rn = np.sqrt((r * r).sum(0))
    a = -GM_E * r / rn**3
    # J2 (equatorial frame ~ ICRF; precession negligible for J2 at these ranges)
    z2 = (r[2] / rn) ** 2
    k = 1.5 * J2 * GM_E * RE**2 / rn**5
    a = a + k * r * np.stack([5 * z2 - 1, 5 * z2 - 1, 5 * z2 - 3])
    for rb, gm in ((rm, GM_M), (rs, GM_S)):
        d = rb - r
        dn = np.sqrt((d * d).sum(0))
        bn = np.sqrt((rb * rb).sum(0))
        a = a + gm * (d / dn**3 - rb / bn**3)
    if np.any(amr):
        d = r - rs                       # Sun -> sat
        dn = np.sqrt((d * d).sum(0))
        a = a + P_SRP * amr * (AU / dn) ** 2 * d / dn   # no shadow model
    return a


def rhs(tau, y, amr, jd0):
    n = y.size // 6
    s = y.reshape(6, n)
    a = accel(jd0 + tau, s[:3], amr)
    return np.vstack([s[3:] * 86400.0, a * 86400.0]).ravel()


def propagate(jd0, y0, jd_eval, amr=0.0, rtol=1e-11, atol=1e-6):
    """y0: (6,) or (6,N); jd_eval monotonic (forward or backward from jd0).
    Returns (len(jd_eval), 6) or (len(jd_eval), 6, N)."""
    y0 = np.asarray(y0, float)
    yy = y0.reshape(6, -1)
    tau = np.asarray(jd_eval, float) - jd0
    tend = tau[-1] if tau[-1] != 0 else 1e-9
    sol = solve_ivp(rhs, (0.0, tend), yy.ravel(), method="DOP853", t_eval=tau, rtol=rtol,
                    atol=atol, args=(np.asarray(amr, float), jd0))
    if sol.status != 0 or sol.y.shape[1] != len(tau):
        raise RuntimeError(f"integration failed: {sol.message}")
    out = sol.y.reshape(6, yy.shape[1], -1)
    return np.moveaxis(out, -1, 0) if y0.ndim == 2 else out[:, 0, :].T


def elements(r, v, mu=GM_E):
    """Osculating elements; r,v (...,3). Returns dict of arrays (deg)."""
    r = np.asarray(r); v = np.asarray(v)
    h = np.cross(r, v)
    rn = np.linalg.norm(r, axis=-1); vn2 = (v * v).sum(-1); hn = np.linalg.norm(h, axis=-1)
    en = vn2 / 2 - mu / rn
    a = -mu / (2 * en)
    ev = np.cross(v, h) / mu - r / rn[..., None]
    e = np.linalg.norm(ev, axis=-1)
    inc = np.degrees(np.arccos(np.clip(h[..., 2] / hn, -1, 1)))
    nvec = np.stack([-h[..., 1], h[..., 0], np.zeros_like(hn)], -1)
    nn = np.linalg.norm(nvec, axis=-1)
    raan = np.degrees(np.arctan2(nvec[..., 1], nvec[..., 0])) % 360
    argp = np.degrees(np.arccos(np.clip((nvec * ev).sum(-1) / (nn * e), -1, 1)))
    argp = np.where(ev[..., 2] < 0, 360 - argp, argp)
    return dict(a=a, e=e, i=inc, raan=raan, argp=argp, q=a * (1 - e), Q=a * (1 + e),
                P=2 * np.pi * np.sqrt(np.abs(a) ** 3 / mu) / 86400.0, energy=en)
