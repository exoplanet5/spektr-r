"""Joint inversion of the two light curves (2026-12-19 and 2026-12-25): brightness tables over orientation, torque-free
rotation, and the cost with the reflectances solved linearly.

Shared by both nights: direction of the angular momentum, principal axes in the body, moment ratios, wobble amplitude,
wing angle, reflectances.  Separate for each night: rotation period, rotation phase, wobble phase (the period changed by
0.8 % between the nights, so the phase cannot be carried across).

Table: for a fixed phase angle (constant to 0.15 deg within a night) the brightness of each material depends only on the
Sun's direction in the body (longitude, latitude) and on the roll of the observer about it, so it is computed once on a grid.
"""
import math
import numpy as np
from numba import njit
from scipy.optimize import lsq_linear
import tumble as TB, photomodel as PM
from photomodel import blocked

RHO_MAX = 0.9
KEYS = ["ra", "dec", "th3", "ph3", "kap", "i1", "ratio", "amp", "P_1", "phi_1", "chi_1", "P_2", "phi_2", "chi_2"]


class Night:
    def __init__(self, z, nsub, floor):
        g = z["mask"] if "mask" in z else z["good"]
        self.t = z["t"][g]; self.y = z["flux"][g]; self.e = np.hypot(z["err"][g], floor * np.maximum(self.y, 0.5)); self.nsub = nsub; self.texp = float(z["texp"])
        sub = (np.arange(nsub) - (nsub - 1) / 2) * self.texp / nsub
        self.ts = (self.t[:, None] + sub).ravel(); self.S = np.repeat(z["S"][g], nsub, 0); self.O = np.repeat(z["O"][g], nsub, 0)
        self.phase = float(np.median(np.arccos((self.S * self.O).sum(1)))); self.dist = z["dist"][g]


def roll_frame(sb):
    """Two unit vectors perpendicular to each Sun direction: away from the body's +X, and the third of the set."""
    c = np.sqrt(np.maximum(1 - sb[:, 0] ** 2, 1e-18))
    u = np.stack([c, -sb[:, 0] * sb[:, 1] / c, -sb[:, 0] * sb[:, 2] / c], 1)
    return u, np.cross(sb, u)


def make_table(body, phase, alpha, step=5.0):
    """Grid over colatitude from +X, azimuth about X, observer roll.  Returns (ncol, naz, nroll, NMAT * (1 + K)) float32."""
    n = int(round(360 / step)); th = np.radians(np.arange(0, 180 + step / 2, step)); th = np.clip(th, 1e-4, math.pi - 1e-4); az = 2 * math.pi * np.arange(n) / n
    T, A, W = np.meshgrid(th, az, az, indexing="ij"); T, A, W = T.ravel(), A.ravel(), W.ravel()
    s = np.stack([np.cos(T), np.sin(T) * np.cos(A), np.sin(T) * np.sin(A)], 1); u, v = roll_frame(s)
    o = math.cos(phase) * s + math.sin(phase) * (np.cos(W)[:, None] * u + np.sin(W)[:, None] * v)
    return PM.basis(s, o, *body, alpha).reshape(len(th), n, n, -1).astype(np.float32)


@njit(cache=True, fastmath=True)
def lookup(R, S, O, tab, nsub):
    """Tri-linear interpolation of the table along the attitude history, averaged over each exposure."""
    n1, n2, n3, nc = tab.shape; T = R.shape[0]; out = np.zeros((T // nsub, nc)); d1 = math.pi / (n1 - 1); d2 = 2 * math.pi / n2; w = 1.0 / nsub
    for t in range(T):
        s0 = s1 = s2 = o0 = o1 = o2 = 0.0
        for j in range(3):
            s0 += R[t, j, 0] * S[t, j]; s1 += R[t, j, 1] * S[t, j]; s2 += R[t, j, 2] * S[t, j]
            o0 += R[t, j, 0] * O[t, j]; o1 += R[t, j, 1] * O[t, j]; o2 += R[t, j, 2] * O[t, j]
        c = math.sqrt(max(1 - s0 * s0, 1e-18)); u0, u1, u2 = c, -s0 * s1 / c, -s0 * s2 / c
        v0, v1, v2 = s1 * u2 - s2 * u1, s2 * u0 - s0 * u2, s0 * u1 - s1 * u0
        a = math.acos(max(-1.0, min(1.0, s0))) / d1; b = (math.atan2(s2, s1) / d2) % n2
        g = (math.atan2(o0 * v0 + o1 * v1 + o2 * v2, o0 * u0 + o1 * u1 + o2 * u2) / d2) % n3
        i = min(int(a), n1 - 2); j = int(b) % n2; k = int(g) % n3; fa, fb, fg = a - i, b - int(b), g - int(g); q = t // nsub
        for ii in range(2):
            for jj in range(2):
                for kk in range(2):
                    x = (fa if ii else 1 - fa) * (fb if jj else 1 - fb) * (fg if kk else 1 - fg) * w
                    row = tab[i + ii, (j + jj) % n2, (k + kk) % n3]
                    for m in range(nc): out[q, m] += x * row[m]
    return out


def attitude(p, k, ts, dt=2.0):
    """Body -> inertial matrices of night k (1 or 2).  ratio = P2 / P1 (wobble over rotation); i1 < 1: axis 3 has the largest
    moment, i1 > 1: the smallest.  i2 follows from i1 and ratio (small-wobble relation)."""
    r2 = 1 / p["ratio"] ** 2; i1 = p["i1"]; c = r2 * i1 / (1 - i1); i2 = 1 / (1 + c)
    a, b = math.radians(p["th3"]), math.radians(p["ph3"])
    B = TB.frame_from_axis(np.array([math.cos(a), math.sin(a) * math.cos(b), math.sin(a) * math.sin(b)]), ref=np.array([1.0, 0, 0]))
    q = math.radians(p["kap"]); B = B @ np.array([[math.cos(q), -math.sin(q), 0], [math.sin(q), math.cos(q), 0], [0, 0, 1.0]])
    I = np.array([i1, i2, 1.0]); tied = "tau" in p; j = 1 if tied else k; w3 = 2 * math.pi / p[f"P_{j}"]; x = math.radians(p[f"chi_{j}"])
    w0 = w3 * np.array([p["amp"] * math.cos(x), p["amp"] * math.sin(x), 1.0]); L = I * w0; Lm = np.linalg.norm(L); L = L / Lm
    if tied and k == 2: L = polhode(L, I, p["tau"], 2.0); w0 = Lm * p["P_1"] / p["P_2"] * L / I      # same energy / L^2 on both nights
    f = math.radians(p[f"phi_{k}"]); F = TB.frame_from_axis(TB.unit(p["ra"], p["dec"]))
    Q0 = F @ np.array([[math.cos(f), -math.sin(f), 0], [math.sin(f), math.cos(f), 0], [0, 0, 1.0]]) @ TB.frame_from_axis(L).T
    if ts is None: return TB.quat_from_matrix(Q0), w0, I, B
    return TB.rotate(TB.quat_from_matrix(Q0), w0, I, ts + 15.0, dt) @ B.T


def solve(C, y, e, ridge=0.02):
    """Bounded linear reflectances: 0 <= x <= RHO_MAX, with a weak pull to 0.15 so that unseen parts stay finite."""
    n = C.shape[1]; A = np.vstack([C / e[:, None], np.eye(n) * ridge / 0.15]); b = np.concatenate([y / e, np.full(n, ridge)])
    x = lsq_linear(A, b, bounds=(0, RHO_MAX), method="bvls").x; r = (y - C @ x) / e
    return float(r @ r), x, r


@njit(cache=True, fastmath=True)
def fast_solve(C, y, e, lo, hi, x0, w0):
    """Linear reflectances within [lo, hi] and with a Gaussian prior (centre x0, weight w0 = 1 / sigma^2), by coordinate descent."""
    n = C.shape[1]; m = C.shape[0]; H = np.zeros((n, n)); g = np.zeros(n); x = x0.copy()
    for i in range(m):
        w = 1 / (e[i] * e[i])
        for a in range(n):
            g[a] += w * C[i, a] * y[i]
            for b in range(a, n): H[a, b] += w * C[i, a] * C[i, b]
    for a in range(n):
        for b in range(a): H[a, b] = H[b, a]
        H[a, a] += w0[a]; g[a] += w0[a] * x0[a]
    for _ in range(400):
        ch = 0.0
        for a in range(n):
            s = g[a]
            for b in range(n): s -= H[a, b] * x[b]
            v = min(max(x[a] + s / H[a, a], lo[a]), hi[a]); ch = max(ch, abs(v - x[a])); x[a] = v
        if ch < 1e-5: break
    r = np.empty(m)
    for i in range(m):
        s = 0.0
        for a in range(n): s += C[i, a] * x[a]
        r[i] = (y[i] - s) / e[i]
    return x, r


def spin_matrices(L, e3, phases):
    """Steady rotation about e3 (body) held along L (inertial): body -> inertial at the given rotation phases (rad)."""
    F = TB.frame_from_axis(L); B = TB.frame_from_axis(e3, ref=np.array([1.0, 0, 0])); c, s = np.cos(phases), np.sin(phases)
    Z = np.zeros((len(phases), 3, 3)); Z[:, 0, 0] = c; Z[:, 0, 1] = -s; Z[:, 1, 0] = s; Z[:, 1, 1] = c; Z[:, 2, 2] = 1
    return F @ Z @ B.T


def columns(K):
    """Limits and priors of the table columns (NMAT x (1 + K)).  The glossy prior holds for the sum over the K roughnesses."""
    q = []
    for m in range(PM.NMAT):
        (a, b, c, d), (e, f, g, h) = PM.PRIOR[m]; q += [(a, b, c, d)] + [(e, f / K, g / K, h / math.sqrt(K))] * K
    q = np.array(q); return q[:, 0].copy(), q[:, 1].copy(), q[:, 2].copy(), 1 / q[:, 3] ** 2


def exact_solve(H, g, lo, hi, x):
    """Minimum of x H x / 2 - g x inside [lo, hi]: active set started from x, exact at the end (KKT conditions checked)."""
    n = len(g); fix = hi <= lo; x = np.clip(x, lo, hi); at = np.where(fix, 1, np.where(x <= lo, -1, np.where(x >= hi, 1, 0)))
    for _ in range(6 * n):
        f = at == 0; y = np.where(at < 0, lo, hi).astype(float)
        if f.any(): y[f] = np.linalg.solve(H[np.ix_(f, f)], g[f] - H[np.ix_(f, ~f)] @ y[~f])
        bad = f & ((y < lo - 1e-12) | (y > hi + 1e-12))
        if bad.any():                                       # go towards y until the first limit is met
            d = y - x; t = np.where(bad, np.where(d < 0, (lo - x) / np.where(d == 0, 1, d), (hi - x) / np.where(d == 0, 1, d)), np.inf); i = int(np.argmin(t)); x = np.where(f, x + max(t[i], 0) * d, y); at[i] = -1 if d[i] < 0 else 1; continue
        x = y; r = H @ x - g; v = np.where((at < 0) & ~fix, -r, np.where((at > 0) & ~fix, r, -np.inf)); i = int(np.argmax(v))
        if v[i] <= 1e-9 * max(1.0, abs(g).max()): break
        at[i] = 0
    return x


# ---------------------------------------------------------------- general torque-free motion with physical moments
FULL = ["ra", "dec", "lth", "lph", "phi_1", "P_1", "tau", "phi_2", "P_2", "i1", "i2", "tilt"]


@njit(cache=True)
def polhode(l0, I, s, dt):
    """Direction of the angular momentum in the principal frame after s seconds of motion with |L| / I3 = 2 pi / 107.8 s."""
    k = 2 * math.pi / 107.8; l = l0.copy(); n = max(1, int(math.ceil(abs(s) / dt))); h = s / n
    def f(v):
        w = v / I * k
        return np.array([v[1] * w[2] - v[2] * w[1], v[2] * w[0] - v[0] * w[2], v[0] * w[1] - v[1] * w[0]])
    for _ in range(n):
        a = f(l); b = f(l + h / 2 * a); c = f(l + h / 2 * b); d = f(l + h * c); l = l + h / 6 * (a + 2 * b + 2 * c + d)
    return l / math.sqrt((l * l).sum())


def attitude_full(p, k, ts, dt=2.0):
    """Night k of a rigid body with moments (i1, i2, 1) about X', Y, Z' (X', Z' tilted about Y by `tilt`).
    lth, lph: angular momentum in the body at the start of night 1 (angle from Z', azimuth from X'); night 2 lies on the same
    polhode, tau seconds along it (same energy / L^2).  P_k = 2 pi I3 / L: the length of a pure turn about Z'."""
    I = np.array([p["i1"], p["i2"], 1.0]); a, b = math.radians(p["lth"]), math.radians(p["lph"])
    l = np.array([math.sin(a) * math.cos(b), math.sin(a) * math.sin(b), math.cos(a)])
    if k == 2: l = polhode(l, I, p["tau"], 2.0)
    e = math.radians(p["tilt"]); B = np.array([[math.cos(e), 0, math.sin(e)], [0, 1.0, 0], [-math.sin(e), 0, math.cos(e)]])
    f = math.radians(p[f"phi_{k}"]); c, s = math.cos(f), math.sin(f)
    Q0 = TB.frame_from_axis(TB.unit(p["ra"], p["dec"])) @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]]) @ TB.frame_from_axis(l).T
    w0 = 2 * math.pi / p[f"P_{k}"] * l / I
    if ts is None: return TB.quat_from_matrix(Q0), w0, I, B              # initial state only (15 s before the first exposure)
    return TB.rotate(TB.quat_from_matrix(Q0), w0, I, ts + 15.0, dt) @ B.T


def tumble_rate(l, I, dish, span=2156.0):
    """Mean rate at which the dish axis goes round L (turns per second), for |L| / I3 = 2 pi / 107.8 s."""
    t = np.arange(0, span, 4.0); R = TB.rotate(TB.quat_from_matrix(TB.frame_from_axis(l).T), 2 * math.pi / 107.8 * l / I, I, t, 4.0) @ dish
    return np.polyfit(t, np.unwrap(np.arctan2(R[:, 1], R[:, 0])), 1)[0] / (2 * math.pi)


@njit(cache=True, fastmath=True)
def antenna(R, S, O, n, c, r, dish, cyl, plate, nsub):
    """Front face of the 1.5-m antenna with a free pointing n: A ci ce per exposure, visibility from three points of the disc."""
    T = R.shape[0]; out = np.zeros((T // nsub, 1)); a = 1.0 if abs(n[0]) < 0.8 else 0.0
    u = np.array([a - n[0] * n[0] * a, 1 - a - n[1] * n[0] * a, 0.0]); k = a * n[0] + (1 - a) * n[1]
    u = np.array([a - k * n[0], 1 - a - k * n[1], -k * n[2]]); u /= math.sqrt((u * u).sum()); v = np.cross(n, u)
    for t in range(T):
        s = R[t].T @ S[t]; o = R[t].T @ O[t]; ci = (n * s).sum(); ce = (n * o).sum()
        if ci <= 0 or ce <= 0: continue
        vis = 0.0
        for j in range(3):
            w = 2.0944 * j; p = c + 0.6 * r * (math.cos(w) * u + math.sin(w) * v) + 2e-3 * n
            if not blocked(p[0], p[1], p[2], s[0], s[1], s[2], dish, cyl, plate) and not blocked(p[0], p[1], p[2], o[0], o[1], o[2], dish, cyl, plate): vis += 1 / 3
        out[t // nsub, 0] += math.pi * r * r * ci * ce * vis / nsub
    return out
