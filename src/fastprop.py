"""Compiled long-term propagator for the ensemble runs (numba).

Forces: Earth GM + EGM96 4x4 at every distance (Earth-fixed frame = precession-nutation at the table epoch x Earth
rotation angle, UT1 = UTC; cutting the tesseral terms beyond 100,000 km costs 600 km after two years on this orbit);
Moon, Sun, Venus and Jupiter point masses from DE440 (cubic Hermite tables of
the geocentric positions, 3-hour and 1-day nodes); the Earth's Schwarzschild term; cannonball radiation pressure (AMR = Cr A / m in m^2/kg, 4.56e-6 N/m^2
at 1 AU) times the lit fraction of the Sun (umbra / linear penumbra of the Earth).
Integrator: the DOP853 8th-order step with step length eta * min(sqrt(r^3/GM)) over Earth and Moon.

Unlike HPOP it has the Earth's oblateness, which matters for an orbit whose perigee goes down to 7-10 thousand km.

`run` returns for one orbit
  * the state at every apogee (one row per revolution) with the smallest geocentric and selenocentric distances of the
    revolution that ends there, and
  * optionally states on a uniform output grid,
and stops at Earth re-entry (perigee below 120 km altitude), lunar impact, or 3 million km from the Earth.
State km, km/s, ICRF geocentric; time in seconds from the table epoch (JD TT).
"""
import math
import numpy as np
from numba import njit
from scipy.integrate._ivp import dop853_coefficients as _D
import dyn

GM_E, GM_M, GM_S = dyn.GM_E, dyn.GM_M, dyn.GM_S
RE, AU = dyn.RE, dyn.AU
J2, J3, J4 = 1.08262668e-3, -2.5327e-6, -1.6196e-6
P_SRP = dyn.P_SRP
R_MOON = 1737.4
R_REENTRY = RE + 120.0
R_ESCAPE = 3.0e6
OMEGA_E = 7.292115146706979e-5      # rad/s
GM_V, GM_J = 324858.592, 126712764.1
R_SUN = 695700.0
C2 = 299792.458 ** 2
R_HARM = 1.0e9
GME96, RE96 = 398600.4415, 6378.1363
NS = 12
A = np.ascontiguousarray(_D.A[:NS, :NS])
B = np.ascontiguousarray(_D.B)
C = np.ascontiguousarray(_D.C[:NS])
DT_MOON, DT_SUN = 10800.0, 86400.0
EV_NAMES = {0: "none", 1: "earth reentry", 2: "moon impact", 3: "escape"}


def tables(jd0, jd1):
    """Everything `run` needs for jd0 .. jd1 (TT): (jd0, env).  env = Moon, Sun, Venus, Jupiter tables (geocentric
    position and velocity), the ICRF -> Earth-fixed matrix at jd0 without the rotation angle, that angle at jd0 and
    its rate, and the unnormalised EGM96 coefficients to 4x4."""
    import erfa, force
    out = []
    e = lambda jd: dyn._ssb_emb.compute_and_differentiate(jd)
    ee = lambda jd: dyn._emb_earth.compute_and_differentiate(jd)

    def planet(seg):
        def f(jd):
            p, v = seg.compute_and_differentiate(jd); p1, v1 = e(jd); p2, v2 = ee(jd)
            return p - p1 - p2, (v - v1 - v2) / 86400.0
        return f
    for dt, f in ((DT_MOON, dyn.moon_geo), (DT_SUN, dyn.sun_geo), (DT_SUN, planet(force._ssb_venus)), (DT_SUN, planet(force._ssb_jup))):
        n = int(math.ceil((jd1 - jd0) * 86400.0 / dt)) + 3
        jd = jd0 + (np.arange(n) - 1) * dt / 86400.0
        p, v = f(jd)
        out.append(np.ascontiguousarray(np.concatenate([p.T, v.T], axis=1)))
    npb = np.ascontiguousarray(erfa.pnm06a(jd0, 0.0))
    era0 = erfa.era00(jd0 - force.TT_UTC, 0.0)
    Cn, Sn = force.load_gravity(4)
    return jd0, (out[0], out[1], out[2], out[3], npb, np.array([era0, OMEGA_E]), np.ascontiguousarray(Cn), np.ascontiguousarray(Sn))


@njit(cache=True, fastmath=True)
def _body(t, dt, tab, out):
    s = t / dt + 1.0
    k = int(math.floor(s))
    if k < 0:
        k = 0
    if k > tab.shape[0] - 2:
        k = tab.shape[0] - 2
    u = s - k
    h00 = (1 + 2 * u) * (1 - u) * (1 - u); h10 = u * (1 - u) * (1 - u)
    h01 = u * u * (3 - 2 * u); h11 = u * u * (u - 1)
    for j in range(3):
        out[j] = h00 * tab[k, j] + h10 * dt * tab[k, 3 + j] + h01 * tab[k + 1, j] + h11 * dt * tab[k + 1, 3 + j]


@njit(cache=True, fastmath=True)
def _grav(xb, yb, zb, Cn, Sn, out):
    """Degree 2..4 terms at an Earth-fixed position (Montenbruck & Gill 3.2; as ~/ciscluar/neocpsat/hamcore.py)."""
    nmax = 4
    r2 = xb * xb + yb * yb + zb * zb
    q = RE96 / r2
    X, Y, Z, R = xb * q, yb * q, zb * q, RE96 * q
    V = np.zeros((nmax + 2, nmax + 2)); W = np.zeros((nmax + 2, nmax + 2))
    V[0, 0] = RE96 / math.sqrt(r2)
    for m in range(nmax + 2):
        if m > 0:
            V[m, m] = (2 * m - 1) * (X * V[m - 1, m - 1] - Y * W[m - 1, m - 1])
            W[m, m] = (2 * m - 1) * (X * W[m - 1, m - 1] + Y * V[m - 1, m - 1])
        if m + 1 < nmax + 2:
            V[m + 1, m] = (2 * m + 1) * Z * V[m, m]
            W[m + 1, m] = (2 * m + 1) * Z * W[m, m]
        for n in range(m + 2, nmax + 2):
            V[n, m] = ((2 * n - 1) * Z * V[n - 1, m] - (n + m - 1) * R * V[n - 2, m]) / (n - m)
            W[n, m] = ((2 * n - 1) * Z * W[n - 1, m] - (n + m - 1) * R * W[n - 2, m]) / (n - m)
    ax = 0.0; ay = 0.0; az = 0.0
    for n in range(2, nmax + 1):
        ax -= Cn[n, 0] * V[n + 1, 1]; ay -= Cn[n, 0] * W[n + 1, 1]; az -= (n + 1) * Cn[n, 0] * V[n + 1, 0]
        for m in range(1, n + 1):
            c, s = Cn[n, m], Sn[n, m]
            f = (n - m + 1) * (n - m + 2)
            ax += 0.5 * (-c * V[n + 1, m + 1] - s * W[n + 1, m + 1] + f * (c * V[n + 1, m - 1] + s * W[n + 1, m - 1]))
            ay += 0.5 * (-c * W[n + 1, m + 1] + s * V[n + 1, m + 1] + f * (-c * W[n + 1, m - 1] + s * V[n + 1, m - 1]))
            az += (n - m + 1) * (-c * V[n + 1, m] - s * W[n + 1, m])
    k = GME96 / (RE96 * RE96)
    out[0], out[1], out[2] = ax * k, ay * k, az * k


@njit(cache=True, fastmath=True)
def _third(x, y, z, rb, gm, a):
    dx, dy, dz = rb[0] - x, rb[1] - y, rb[2] - z
    d2 = dx * dx + dy * dy + dz * dz; d3 = d2 * math.sqrt(d2)
    b2 = rb[0] * rb[0] + rb[1] * rb[1] + rb[2] * rb[2]; b3 = b2 * math.sqrt(b2)
    a[0] += gm * (dx / d3 - rb[0] / b3); a[1] += gm * (dy / d3 - rb[1] / b3); a[2] += gm * (dz / d3 - rb[2] / b3)


@njit(cache=True, fastmath=True)
def _accel(t, y, amr, env, mode, dy):
    """mode: 0 point-mass Earth; 2 J2 only; 4 EGM96 4x4 (inside R_HARM), planets, Schwarzschild term and shadow."""
    moon, sun, venus, jup, npb, rot, Cn, Sn = env
    rm = np.empty(3); rs = np.empty(3); rb = np.empty(3); a = np.zeros(3); g = np.empty(3)
    _body(t, DT_MOON, moon, rm); _body(t, DT_SUN, sun, rs)
    x, yy, z = y[0], y[1], y[2]
    r2 = x * x + yy * yy + z * z; r = math.sqrt(r2)
    k = -GM_E / (r2 * r)
    a[0], a[1], a[2] = k * x, k * yy, k * z
    if mode >= 4 and r < R_HARM:
        th = rot[0] + rot[1] * t
        c, s = math.cos(th), math.sin(th)
        p0 = npb[0, 0] * x + npb[0, 1] * yy + npb[0, 2] * z
        p1 = npb[1, 0] * x + npb[1, 1] * yy + npb[1, 2] * z
        p2 = npb[2, 0] * x + npb[2, 1] * yy + npb[2, 2] * z
        _grav(c * p0 + s * p1, -s * p0 + c * p1, p2, Cn, Sn, g)
        g0 = c * g[0] - s * g[1]; g1 = s * g[0] + c * g[1]
        a[0] += npb[0, 0] * g0 + npb[1, 0] * g1 + npb[2, 0] * g[2]
        a[1] += npb[0, 1] * g0 + npb[1, 1] * g1 + npb[2, 1] * g[2]
        a[2] += npb[0, 2] * g0 + npb[1, 2] * g1 + npb[2, 2] * g[2]
    elif mode >= 2:
        s = z / r
        k2 = 1.5 * J2 * GM_E * RE * RE / (r2 * r2 * r)
        a[0] += k2 * x * (5 * s * s - 1); a[1] += k2 * yy * (5 * s * s - 1); a[2] += k2 * z * (5 * s * s - 3)
    _third(x, yy, z, rm, GM_M, a)
    _third(x, yy, z, rs, GM_S, a)
    if mode >= 4:
        v2 = y[3] * y[3] + y[4] * y[4] + y[5] * y[5]; rv = x * y[3] + yy * y[4] + z * y[5]
        kg = GM_E / (C2 * r2 * r)                          # Schwarzschild term of the Earth
        a[0] += kg * ((4 * GM_E / r - v2) * x + 4 * rv * y[3])
        a[1] += kg * ((4 * GM_E / r - v2) * yy + 4 * rv * y[4])
        a[2] += kg * ((4 * GM_E / r - v2) * z + 4 * rv * y[5])
        _body(t, DT_SUN, venus, rb); _third(x, yy, z, rb, GM_V, a)
        _body(t, DT_SUN, jup, rb); _third(x, yy, z, rb, GM_J, a)
    if amr != 0.0:
        sx, sy, sz = rs[0] - x, rs[1] - yy, rs[2] - z
        e2 = sx * sx + sy * sy + sz * sz; e1 = math.sqrt(e2)
        f = -P_SRP * amr * AU * AU / (e2 * e1)
        if mode >= 4:
            cosc = -(x * sx + yy * sy + z * sz) / (r * e1)
            if cosc > 0:                                   # the Earth is on the Sun's side of the sky
                asun = math.asin(min(1.0, R_SUN / e1)); bear = math.asin(min(1.0, RE / r))
                cc = math.acos(min(1.0, cosc))
                if cc < asun + bear:
                    if cc <= bear - asun:
                        f = 0.0
                    elif cc > abs(bear - asun):
                        f *= (cc - (bear - asun)) / (2 * asun)
                    else:
                        f *= 1 - (bear / asun) ** 2
        a[0] += f * sx; a[1] += f * sy; a[2] += f * sz
    dy[0], dy[1], dy[2], dy[3], dy[4], dy[5] = y[3], y[4], y[5], a[0], a[1], a[2]


@njit(cache=True, fastmath=True)
def _peri(r0, r1, r2, v0, v1, v2, mu):
    hx = r1 * v2 - r2 * v1; hy = r2 * v0 - r0 * v2; hz = r0 * v1 - r1 * v0
    h2 = hx * hx + hy * hy + hz * hz
    rn = math.sqrt(r0 * r0 + r1 * r1 + r2 * r2)
    en = 0.5 * (v0 * v0 + v1 * v1 + v2 * v2) - mu / rn
    e = math.sqrt(max(1 + 2 * en * h2 / (mu * mu), 0.0))
    return h2 / mu / (1 + e)


@njit(cache=True, fastmath=True)
def run(y0, t0, t1, amr, env, eta, mode, out_dt, max_rev, max_out):
    """Integrate from t0 to t1 (s from the table epoch).  Returns (apo, n_apo, out, n_out, event, t_event, y_end).
    apo rows: t, x, y, z, vx, vy, vz, q_min, dmoon_min, t_dmoon  (the last three: the revolution that ends at this apogee)."""
    y = y0.copy(); t = t0
    moon = env[0]
    K = np.zeros((NS, 6)); yt = np.empty(6); dy = np.empty(6); rm = np.empty(3)
    apo = np.zeros((max_rev, 10)); n_apo = 0
    out = np.zeros((max_out, 7)); n_out = 0
    t_next = t0
    q_min = 1e30; dm_min = 1e30; t_dm = t0
    rv_prev = y[0] * y[3] + y[1] * y[4] + y[2] * y[5]
    event = 0; t_event = t1
    while t < t1 - 1e-6:
        if out_dt > 0 and t >= t_next - 1e-6 and n_out < max_out:
            out[n_out, 0] = t
            for j in range(6):
                out[n_out, 1 + j] = y[j]
            n_out += 1; t_next += out_dt
        r = math.sqrt(y[0] * y[0] + y[1] * y[1] + y[2] * y[2])
        _body(t, DT_MOON, moon, rm)
        dmx, dmy, dmz = y[0] - rm[0], y[1] - rm[1], y[2] - rm[2]
        dm = math.sqrt(dmx * dmx + dmy * dmy + dmz * dmz)
        # ---- events
        if r > R_ESCAPE:
            event = 3; t_event = t; break
        if r < 30000.0:
            if _peri(y[0], y[1], y[2], y[3], y[4], y[5], GM_E) < R_REENTRY and rv_prev < 0:
                event = 1; t_event = t; break
        if dm < 20000.0:
            tb = np.empty(3); _body(t + 1.0, DT_MOON, moon, tb)
            wx, wy, wz = y[3] - (tb[0] - rm[0]), y[4] - (tb[1] - rm[1]), y[5] - (tb[2] - rm[2])
            if dm < R_MOON or (_peri(dmx, dmy, dmz, wx, wy, wz, GM_M) < R_MOON and dmx * wx + dmy * wy + dmz * wz < 0):
                event = 2; t_event = t; break
        if r < 60000.0:
            q = _peri(y[0], y[1], y[2], y[3], y[4], y[5], GM_E)
            if q < q_min:
                q_min = q
        elif r < q_min:
            q_min = r
        if dm < dm_min:
            dm_min = dm; t_dm = t
        # ---- step
        h = eta * min(math.sqrt(r * r * r / GM_E), math.sqrt(dm * dm * dm / GM_M))
        if h > t1 - t:
            h = t1 - t
        if out_dt > 0 and h > t_next - t and t_next - t > 1e-6:
            h = t_next - t
        _accel(t, y, amr, env, mode, dy)
        for j in range(6):
            K[0, j] = dy[j]
        for s in range(1, NS):
            for j in range(6):
                acc = 0.0
                for i in range(s):
                    acc += A[s, i] * K[i, j]
                yt[j] = y[j] + h * acc
            _accel(t + C[s] * h, yt, amr, env, mode, dy)
            for j in range(6):
                K[s, j] = dy[j]
        for j in range(6):
            acc = 0.0
            for i in range(NS):
                acc += B[i] * K[i, j]
            y[j] += h * acc
        t += h
        rv = y[0] * y[3] + y[1] * y[4] + y[2] * y[5]
        if rv_prev > 0 and rv <= 0 and n_apo < max_rev:          # apogee passed in this step
            apo[n_apo, 0] = t - h * (-rv) / (rv_prev - rv)
            for j in range(6):
                apo[n_apo, 1 + j] = y[j]
            apo[n_apo, 7] = q_min; apo[n_apo, 8] = dm_min; apo[n_apo, 9] = t_dm
            n_apo += 1
            q_min = 1e30; dm_min = 1e30
        rv_prev = rv
    if out_dt > 0 and n_out < max_out and event == 0:
        out[n_out, 0] = t
        for j in range(6):
            out[n_out, 1 + j] = y[j]
        n_out += 1
    return apo[:n_apo], n_apo, out[:n_out], n_out, event, t_event, y


def propagate(jd0, y0, jd1, amr, tabs=None, eta=0.02, mode=4, out_step_d=0.0):
    """Convenience wrapper: epoch and end as JD TT.  Returns dict(apo, out, event, jd_event, y_end)."""
    if tabs is None:
        tabs = tables(jd0, jd1)
    tj, env = tabs
    nrev = int((jd1 - jd0) / 4.0) + 100
    nout = int((jd1 - jd0) / out_step_d) + 3 if out_step_d > 0 else 1
    apo, na, out, no, ev, tev, ye = run(np.asarray(y0, float), (jd0 - tj) * 86400.0, (jd1 - tj) * 86400.0, float(amr), env,
                                        eta, mode, out_step_d * 86400.0, nrev, nout)
    apo = apo.copy(); out = out.copy()
    apo[:, 0] = tj + apo[:, 0] / 86400.0; apo[:, 9] = tj + apo[:, 9] / 86400.0
    out[:, 0] = tj + out[:, 0] / 86400.0
    return dict(apo=apo, out=out, event=EV_NAMES[ev], jd_event=tj + tev / 86400.0, y_end=ye)
