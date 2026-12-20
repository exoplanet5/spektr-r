"""Precise geocentric force model for the orbit fits (perigee 6,600-36,000 km: Earth's tesseral gravity matters).

  * Earth: GM + EGM96 harmonics to degree/order NMAX in the Earth-fixed frame
    (rotation = Earth rotation angle x IAU 2006/2000A precession-nutation; UT1 = UTC, no polar motion)
  * Moon, Sun, Venus, Jupiter point masses (DE440)
  * Schwarzschild term of the Earth
  * Find_Orb-style A1/A2/A3 in the heliocentric R-T-N frame, scaled (1 AU / r_sun)^2, times the lit fraction of the
    Sun's disc (conical umbra / penumbra of the Earth).  A1 alone = cannonball SRP, AMR = A1 / 4.56e-9 m^2/kg.

State km, km/s, ICRF; time JD TT (TDB ~ TT).  Vectorised over N orbits like dyn2.py, whose interface it keeps.
The harmonic recursion is Montenbruck & Gill (2000) 3.2, as in ~/ciscluar/neocpsat/hamcore.py.
"""
import math
import numpy as np
import erfa
from scipy.integrate import solve_ivp
import dyn
from dyn import GM_M, GM_S, AU, moon_geo, sun_geo, elements

EGM = "/Users/mickey/sda/CSS-OEM/data/EGM96low.cof"       # EGM96 to 70x70 (read only, another project's data file)
GM_E = 398600.4415
RE = 6378.1363
GM_V, GM_J = 324858.592, 126712764.1
C2 = 299792.458 ** 2
R_SUN = 695700.0
P_SRP = dyn.P_SRP
TT_UTC = 69.184 / 86400.0
NMAX = 8
R_HARM = 1.0e9                    # harmonics everywhere: J2 is still 7e-12 km/s^2 at 250,000 km, a tenth of the SRP

_kern = dyn._kern
_ssb_venus, _ssb_jup = _kern[0, 2], _kern[0, 5]


def load_gravity(nmax, path=EGM):
    Cn, Sn = np.zeros((nmax + 1, nmax + 1)), np.zeros((nmax + 1, nmax + 1))
    for l in open(path):
        if not l.startswith("RECOEF"):
            continue
        n, m = int(l[6:11]), int(l[11:14])
        if n > nmax:
            continue
        c = float(l[14:38]); s = float(l[38:59]) if l[38:59].strip() else 0.0
        f = math.sqrt((1 if m == 0 else 2) * (2 * n + 1) * math.factorial(n - m) / math.factorial(n + m))
        Cn[n, m], Sn[n, m] = c * f, s * f
    return Cn, Sn


_CS = {}
_NPB = {}


def earth_rotation(jd_tt):
    """3x3 matrix ICRF -> Earth-fixed.  The precession-nutation matrix is cached per quarter day."""
    k = round(jd_tt * 4)
    M = _NPB.get(k)
    if M is None:
        if len(_NPB) > 20000:
            _NPB.clear()
        M = _NPB[k] = erfa.pnm06a(k / 4.0, 0.0)
    era = erfa.era00(jd_tt - TT_UTC, 0.0)
    c, s = math.cos(era), math.sin(era)
    return np.array([[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]]) @ M


def harmonics(rb, nmax):
    """Acceleration (3,N) of the degree >= 2 terms at Earth-fixed positions rb (3,N), km/s^2."""
    if nmax not in _CS:
        _CS[nmax] = load_gravity(nmax)
    Cn, Sn = _CS[nmax]
    x, y, z = rb
    r2 = x * x + y * y + z * z
    q = RE / r2
    X, Y, Z, R = x * q, y * q, z * q, RE * q
    n1 = nmax + 2
    V = [[None] * n1 for _ in range(n1)]; W = [[None] * n1 for _ in range(n1)]
    V[0][0] = RE / np.sqrt(r2); W[0][0] = np.zeros_like(x)
    for m in range(n1):
        if m > 0:
            V[m][m] = (2 * m - 1) * (X * V[m - 1][m - 1] - Y * W[m - 1][m - 1])
            W[m][m] = (2 * m - 1) * (X * W[m - 1][m - 1] + Y * V[m - 1][m - 1])
        if m + 1 < n1:
            V[m + 1][m] = (2 * m + 1) * Z * V[m][m]
            W[m + 1][m] = (2 * m + 1) * Z * W[m][m]
        for n in range(m + 2, n1):
            V[n][m] = ((2 * n - 1) * Z * V[n - 1][m] - (n + m - 1) * R * V[n - 2][m]) / (n - m)
            W[n][m] = ((2 * n - 1) * Z * W[n - 1][m] - (n + m - 1) * R * W[n - 2][m]) / (n - m)
    ax = np.zeros_like(x); ay = np.zeros_like(x); az = np.zeros_like(x)
    for n in range(2, nmax + 1):
        c0 = Cn[n, 0]
        ax -= c0 * V[n + 1][1]; ay -= c0 * W[n + 1][1]; az -= (n + 1) * c0 * V[n + 1][0]
        for m in range(1, n + 1):
            c, s = Cn[n, m], Sn[n, m]
            f = (n - m + 1) * (n - m + 2)
            ax += 0.5 * (-c * V[n + 1][m + 1] - s * W[n + 1][m + 1] + f * (c * V[n + 1][m - 1] + s * W[n + 1][m - 1]))
            ay += 0.5 * (-c * W[n + 1][m + 1] + s * V[n + 1][m + 1] + f * (-c * W[n + 1][m - 1] + s * V[n + 1][m - 1]))
            az += (n - m + 1) * (-c * V[n + 1][m] - s * W[n + 1][m])
    k = GM_E / (RE * RE)
    return np.stack([ax, ay, az]) * k


def lit_fraction(r, rs):
    """Fraction of the Sun's disc seen from r (3,N) past the Earth (sphere of radius RE); rs = geocentric Sun (3,1)."""
    d = rs - r
    dn = np.sqrt((d * d).sum(0)); rn = np.sqrt((r * r).sum(0))
    a = np.arcsin(np.clip(R_SUN / dn, 0, 1))                  # apparent radius of the Sun
    b = np.arcsin(np.clip(RE / rn, 0, 1))                     # ... of the Earth
    c = np.arccos(np.clip(-(r * d).sum(0) / (rn * dn), -1, 1))  # separation of the two centres
    out = np.ones_like(rn)
    full = c <= np.abs(a - b)
    part = (c < a + b) & ~full
    out[full & (b >= a)] = 0.0
    ann = full & (b < a)
    out[ann] = 1 - (b[ann] / a[ann]) ** 2
    if part.any():
        aa, bb, cc = a[part], b[part], c[part]
        x = (cc * cc + aa * aa - bb * bb) / (2 * cc)
        yy = np.sqrt(np.clip(aa * aa - x * x, 0, None))
        area = aa * aa * np.arccos(np.clip(x / aa, -1, 1)) + bb * bb * np.arccos(np.clip((cc - x) / bb, -1, 1)) - cc * yy
        out[part] = 1 - area / (np.pi * aa * aa)
    return out


def accel(jd, r, v, A, nmax=NMAX, shadow=True, planets=True):
    rm, _ = moon_geo(jd)
    rs, vs = sun_geo(jd)
    sh = (3,) + (1,) * (r.ndim - 1)
    rm, rs, vs = rm.reshape(sh), rs.reshape(sh), vs.reshape(sh)
    rn = np.sqrt((r * r).sum(0))
    a = -GM_E * r / rn**3
    near = rn < R_HARM
    if nmax >= 2 and near.any():
        M = earth_rotation(jd)
        a[:, near] += M.T @ harmonics(M @ r[:, near], nmax)
    bodies = [(rm, GM_M), (rs, GM_S)]
    if planets:
        e = dyn._ssb_emb.compute(jd) + dyn._emb_earth.compute(jd)
        bodies += [((_ssb_venus.compute(jd) - e).reshape(sh), GM_V), ((_ssb_jup.compute(jd) - e).reshape(sh), GM_J)]
    for rb, gm in bodies:
        d = rb - r
        dn = np.sqrt((d * d).sum(0))
        bn = np.sqrt((rb * rb).sum(0))
        a = a + gm * (d / dn**3 - rb / bn**3)
    v2 = (v * v).sum(0); rv = (r * v).sum(0)
    a = a + GM_E / (C2 * rn**3) * ((4 * GM_E / rn - v2) * r + 4 * rv * v)
    if np.any(A):
        d = r - rs
        w = v - vs
        dn = np.sqrt((d * d).sum(0))
        R = d / dn
        N = np.cross(d, w, axis=0)
        N = N / np.sqrt((N * N).sum(0))
        T = np.cross(N, R, axis=0)
        f = (AU / dn) ** 2
        if shadow:
            f = f * lit_fraction(r, rs)
        a = a + f * (A[0] * R + A[1] * T + A[2] * N)
    return a


def rhs(tau, y, A, jd0, opt):
    n = y.size // 6
    s = y.reshape(6, n)
    a = accel(jd0 + tau, s[:3], s[3:], A, *opt)
    return np.vstack([s[3:] * 86400.0, a * 86400.0]).ravel()


def propagate(jd0, y0, jd_eval, A=0.0, nmax=NMAX, shadow=True, planets=True, rtol=1e-12, atol=1e-7, dense=False):
    """y0 (6,) or (6,N); A scalar/(3,)/(3,N) km/s^2; jd_eval monotonic away from jd0.  Returns (T,6) or (T,6,N)."""
    y0 = np.asarray(y0, float)
    yy = y0.reshape(6, -1)
    A = np.asarray(A, float)
    if A.ndim == 0:
        A = np.array([A, 0.0, 0.0])
    A = np.broadcast_to(A.reshape(3, -1), (3, yy.shape[1])).copy()
    tau = np.asarray(jd_eval, float) - jd0
    tend = tau[-1] if tau[-1] != 0 else 1e-9
    sol = solve_ivp(rhs, (0.0, tend), yy.ravel(), method="DOP853", t_eval=tau, rtol=rtol, atol=atol,
                    args=(A, jd0, (nmax, shadow, planets)), dense_output=dense)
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
