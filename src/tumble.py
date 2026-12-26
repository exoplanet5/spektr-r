"""3D tumbling-state model of Spektr-R: photometry reduction, viewing geometry, a faceted body with shadowing,
torque-free rigid-body rotation, and the synthetic light curve (20-s exposures).

Body frame (geometric):  +X = boresight of the 10-m dish (concave side), Y = rotation axis of the two solar wings,
Z completes the right-handed set.  Origin at the dish vertex.

Reflection: every facet is a Lambert surface, F / F_sun = rho * A * cos(i) * cos(e) * visibility / (pi d^2), with the dish (paraboloid)
and the bus (cylinder) as occluders for both the Sun and the observer.  The light curve is linear in the albedos of the
components, so they are solved by non-negative least squares for every trial attitude.
Rotation: Euler's equations + quaternion kinematics integrated with RK4 (numba), principal moments (I1, I2, I3) about
principal axes that may be rotated with respect to the geometric ones.
"""
import math
import numpy as np
from numba import njit

# ---------------------------------------------------------------- body
F_DISH = 4.22            # focal length, m
R_DISH = 5.0             # rim radius, m
R_MIRROR = 1.5           # solid aluminised central mirror
BUS_R, BUS_X0, BUS_X1 = 1.25, -3.6, -0.4     # bus + instrument containers as one hexagonal prism behind the vertex (assumed)
FOC_R, FOC_X0, FOC_X1 = 0.65, 4.0, 5.3       # focal container (assumed)
PAN_W, PAN_Y0, PAN_Y1, PAN_X = 1.7, 1.6, 5.2, -2.2   # each wing: width, inner and outer edge along Y, station along X (assumed)
COMP = ["dish front", "dish back", "bus + focal container", "panel cell side", "panel back side"]
NCOMP = len(COMP)


def build_body(delta_deg=0.0, nring=8, nsec=32):
    """Facets: pos (N,3), normal (N,3), area (N,), comp (N,), kind (N,): 0 = on the dish front (self-shadow test),
    1 = on the dish back or elsewhere (test against the dish as an occluder), and bus test flag.
    delta = rotation of the wings about Y: cell-side normal = (cos d, 0, sin d)."""
    P, Nn, A, C, K = [], [], [], [], []
    # dish: rings of equal width in radius
    edges = np.linspace(0.0, R_DISH, nring + 1)
    for a, b in zip(edges[:-1], edges[1:]):
        r = math.sqrt(0.5 * (a * a + b * b))
        slope = r / (2 * F_DISH)
        dA = math.pi * (b * b - a * a) / nsec * math.sqrt(1 + slope * slope)
        for k in range(nsec):
            ph = 2 * math.pi * (k + 0.5) / nsec
            p = np.array([r * r / (4 * F_DISH), r * math.cos(ph), r * math.sin(ph)])
            n = np.array([1.0, -slope * math.cos(ph), -slope * math.sin(ph)]); n /= np.linalg.norm(n)
            P += [p, p]; Nn += [n, -n]; A += [dA, dA]; C += [0, 1]; K += [0, 1]
    # bus: hexagonal prism (6 sides, rear face) and focal container (8 sides, top)
    for (rad, x0, x1, ns, cap) in ((BUS_R, BUS_X0, BUS_X1, 6, -1), (FOC_R, FOC_X0, FOC_X1, 8, +1)):
        for k in range(ns):
            ph = 2 * math.pi * (k + 0.5) / ns
            n = np.array([0.0, math.cos(ph), math.sin(ph)])
            w = 2 * rad * math.tan(math.pi / ns)
            for xx in np.linspace(x0, x1, 5)[:-1] + (x1 - x0) / 8:
                P.append(np.array([xx, rad * n[1], rad * n[2]])); Nn.append(n); A.append(w * (x1 - x0) / 4); C.append(2); K.append(2)
        P.append(np.array([x0 if cap < 0 else x1, 0.0, 0.0])); Nn.append(np.array([float(cap), 0.0, 0.0]))
        A.append(ns * rad * rad * math.tan(math.pi / ns)); C.append(2); K.append(2)
    # solar wings
    d = math.radians(delta_deg)
    n = np.array([math.cos(d), 0.0, math.sin(d)])
    t = np.array([-math.sin(d), 0.0, math.cos(d)])            # across the wing
    for sy in (+1, -1):
        for yy in np.linspace(PAN_Y0, PAN_Y1, 7)[:-1] + (PAN_Y1 - PAN_Y0) / 12:
            for uu in (-PAN_W / 4, PAN_W / 4):
                p = np.array([PAN_X, sy * yy, 0.0]) + uu * t
                dA = PAN_W / 2 * (PAN_Y1 - PAN_Y0) / 6
                P += [p + 0.02 * n, p - 0.02 * n]; Nn += [n, -n]; A += [dA, dA]; C += [3, 4]; K += [3, 3]
    return (np.array(P), np.array(Nn), np.array(A), np.array(C, np.int64), np.array(K, np.int64))


@njit(cache=True, fastmath=True)
def _hits_dish(p, d, own):
    """Does the ray p + t d (t > 0) meet the paraboloid x = r^2 / 4f inside the rim?  own: the ray starts on the surface."""
    a = d[1] * d[1] + d[2] * d[2]
    b = 2 * (p[1] * d[1] + p[2] * d[2]) - 4 * F_DISH * d[0]
    c = p[1] * p[1] + p[2] * p[2] - 4 * F_DISH * p[0]
    eps = 1e-3 if own else 1e-9
    if a < 1e-12:
        if abs(b) < 1e-12:
            return False
        t = -c / b
        if t > eps:
            y = p[1] + t * d[1]; z = p[2] + t * d[2]
            return y * y + z * z < R_DISH * R_DISH
        return False
    disc = b * b - 4 * a * c
    if disc < 0:
        return False
    sq = math.sqrt(disc)
    for t in ((-b - sq) / (2 * a), (-b + sq) / (2 * a)):
        if t > eps:
            y = p[1] + t * d[1]; z = p[2] + t * d[2]
            if y * y + z * z < R_DISH * R_DISH:
                return True
    return False


@njit(cache=True, fastmath=True)
def _hits_cyl(p, d, rad, x0, x1):
    a = d[1] * d[1] + d[2] * d[2]
    if a < 1e-12:
        return False
    b = 2 * (p[1] * d[1] + p[2] * d[2])
    c = p[1] * p[1] + p[2] * p[2] - rad * rad
    disc = b * b - 4 * a * c
    if disc < 0:
        return False
    sq = math.sqrt(disc)
    for t in ((-b - sq) / (2 * a), (-b + sq) / (2 * a)):
        if t > 1e-6:
            x = p[0] + t * d[0]
            if x0 < x < x1:
                return True
    return False


@njit(cache=True, fastmath=True)
def _visible(p, d, kind):
    if kind == 0:
        return not _hits_dish(p, d, True)
    if kind == 1:                                   # dish back: only the bus can be in the way
        return not _hits_cyl(p, d, BUS_R, BUS_X0, BUS_X1)
    if kind == 2:                                   # bus, focal container: the dish
        return not _hits_dish(p, d, False)
    return (not _hits_dish(p, d, False)) and (not _hits_cyl(p, d, BUS_R, BUS_X0, BUS_X1))


@njit(cache=True, fastmath=True)
def components(Rm, S, O, P, Nn, A, C, K):
    """Rm (T,3,3) body -> inertial; S, O (T,3) unit vectors to the Sun and the observer (inertial).
    Returns (T, NCOMP): sum of A cos(i) cos(e) over lit and visible facets, m^2 per unit albedo (the unit of
    load_photometry's flux: a Lambert facet gives F / F_sun = rho A cos(i) cos(e) / (pi d^2))."""
    T = Rm.shape[0]
    out = np.zeros((T, NCOMP))
    sb = np.zeros(3); ob = np.zeros(3)
    for t in range(T):
        for j in range(3):
            sb[j] = Rm[t, 0, j] * S[t, 0] + Rm[t, 1, j] * S[t, 1] + Rm[t, 2, j] * S[t, 2]
            ob[j] = Rm[t, 0, j] * O[t, 0] + Rm[t, 1, j] * O[t, 1] + Rm[t, 2, j] * O[t, 2]
        for i in range(P.shape[0]):
            ci = Nn[i, 0] * sb[0] + Nn[i, 1] * sb[1] + Nn[i, 2] * sb[2]
            if ci <= 0:
                continue
            ce = Nn[i, 0] * ob[0] + Nn[i, 1] * ob[1] + Nn[i, 2] * ob[2]
            if ce <= 0:
                continue
            if _visible(P[i], sb, K[i]) and _visible(P[i], ob, K[i]):
                out[t, C[i]] += A[i] * ci * ce
    return out


# ---------------------------------------------------------------- rotation
@njit(cache=True, fastmath=True)
def _deriv(q, w, I, dq, dw):
    dw[0] = (I[1] - I[2]) / I[0] * w[1] * w[2]
    dw[1] = (I[2] - I[0]) / I[1] * w[2] * w[0]
    dw[2] = (I[0] - I[1]) / I[2] * w[0] * w[1]
    dq[0] = 0.5 * (-q[1] * w[0] - q[2] * w[1] - q[3] * w[2])
    dq[1] = 0.5 * (q[0] * w[0] + q[2] * w[2] - q[3] * w[1])
    dq[2] = 0.5 * (q[0] * w[1] - q[1] * w[2] + q[3] * w[0])
    dq[3] = 0.5 * (q[0] * w[2] + q[1] * w[1] - q[2] * w[0])


@njit(cache=True, fastmath=True)
def rotate(q0, w0, I, t_eval, dt):
    """Torque-free motion.  q = quaternion principal frame -> inertial (scalar first), w = angular velocity in the
    principal frame (rad/s), I = principal moments (any scale).  t_eval ascending from >= 0 (s).  Returns (T,3,3)."""
    q = q0.copy(); w = w0.copy()
    T = t_eval.shape[0]
    out = np.zeros((T, 3, 3))
    k1q = np.zeros(4); k2q = np.zeros(4); k3q = np.zeros(4); k4q = np.zeros(4)
    k1w = np.zeros(3); k2w = np.zeros(3); k3w = np.zeros(3); k4w = np.zeros(3)
    t = 0.0
    for k in range(T):
        while t < t_eval[k] - 1e-12:
            h = min(dt, t_eval[k] - t)
            _deriv(q, w, I, k1q, k1w)
            _deriv(q + 0.5 * h * k1q, w + 0.5 * h * k1w, I, k2q, k2w)
            _deriv(q + 0.5 * h * k2q, w + 0.5 * h * k2w, I, k3q, k3w)
            _deriv(q + h * k3q, w + h * k3w, I, k4q, k4w)
            q = q + h / 6 * (k1q + 2 * k2q + 2 * k3q + k4q)
            w = w + h / 6 * (k1w + 2 * k2w + 2 * k3w + k4w)
            q = q / math.sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3])
            t += h
        a, b, c, d = q[0], q[1], q[2], q[3]
        out[k, 0, 0] = a * a + b * b - c * c - d * d; out[k, 0, 1] = 2 * (b * c - a * d); out[k, 0, 2] = 2 * (b * d + a * c)
        out[k, 1, 0] = 2 * (b * c + a * d); out[k, 1, 1] = a * a - b * b + c * c - d * d; out[k, 1, 2] = 2 * (c * d - a * b)
        out[k, 2, 0] = 2 * (b * d - a * c); out[k, 2, 1] = 2 * (c * d + a * b); out[k, 2, 2] = a * a - b * b - c * c + d * d
    return out


def quat_from_matrix(M):
    """Rotation matrix -> quaternion (scalar first)."""
    tr = np.trace(M)
    if tr > 0:
        s = 2 * math.sqrt(1 + tr)
        q = np.array([s / 4, (M[2, 1] - M[1, 2]) / s, (M[0, 2] - M[2, 0]) / s, (M[1, 0] - M[0, 1]) / s])
    else:
        i = int(np.argmax(np.diag(M))); j, k = (i + 1) % 3, (i + 2) % 3
        s = 2 * math.sqrt(1 + M[i, i] - M[j, j] - M[k, k])
        q = np.zeros(4)
        q[0] = (M[k, j] - M[j, k]) / s; q[1 + i] = s / 4; q[1 + j] = (M[j, i] + M[i, j]) / s; q[1 + k] = (M[k, i] + M[i, k]) / s
    return q / np.linalg.norm(q)


def frame_from_axis(z, ref=None):
    """Right-handed orthonormal frame (columns x, y, z) with the given z; x as close as possible to ref."""
    z = np.asarray(z, float) / np.linalg.norm(z)
    ref = np.array([0.0, 0.0, 1.0]) if ref is None else np.asarray(ref, float)
    if abs(z @ ref) > 0.999:
        ref = np.array([1.0, 0.0, 0.0])
    x = ref - (ref @ z) * z; x /= np.linalg.norm(x)
    return np.column_stack([x, np.cross(z, x), z])


def unit(lon_deg, lat_deg):
    lo, la = math.radians(lon_deg), math.radians(lat_deg)
    return np.array([math.cos(la) * math.cos(lo), math.cos(la) * math.sin(lo), math.sin(la)])


# ---------------------------------------------------------------- data and geometry
T_EXP = 20.0
MAG_SUN = -26.90           # Sun in Gaia G (the photometry zero point is tied to Gaia)
EPS = math.radians(23.4392911)
ECL = np.array([[1, 0, 0], [0, math.cos(EPS), math.sin(EPS)], [0, -math.sin(EPS), math.cos(EPS)]])   # equatorial -> ecliptic


def load_photometry(csv="photometry/measurements.csv", nsub=11):
    """Reduced photometry and viewing geometry.  Flux in m^2 of perfectly reflecting Lambert area at normal incidence
    and emergence, rho A cos(i) cos(e) = 10**(-0.4 (m - MAG_SUN)) * pi * d^2, the unit of `components`."""
    import pandas as pd
    from astropy.time import Time
    import astropy.units as u
    import dyn, force, obs
    d = pd.read_csv(csv)
    jd = d.jd_mid.values
    t = (jd - jd[0]) * 86400.0
    N = np.load("data/fit_novdec.npz")
    tt = Time(jd, format="jd", scale="utc")
    y = force.prop_both(float(N["jd0"]), N["p"][0, :6], tt.tt.jd, N["p"][0, 6:9], nmax=4)
    p, _ = obs.site_location("P13").get_gcrs_posvel(tt)
    ro = p.xyz.to_value(u.km).T - y[:, :3]                     # object -> observer
    rs = dyn.sun_geo(tt.tt.jd)[0].T - y[:, :3]                 # object -> Sun
    dist = np.linalg.norm(ro, axis=1); rsun = np.linalg.norm(rs, axis=1)
    O = ro / dist[:, None]; S = rs / rsun[:, None]
    tl = t - dist / 299792.458 + dist[0] / 299792.458          # light-time corrected (relative) time at the object
    mag = d.mag.values - 5 * np.log10(rsun / 149597870.7)      # to 1 AU from the Sun (+0.035 mag here; the sign was wrong before 2026-12-26)
    flux = 10 ** (-0.4 * (mag - MAG_SUN)) * math.pi * (dist * 1e3) ** 2
    err = np.hypot(flux * d.mag_err.values * 0.921, 0.02 * flux)
    good = (d.mag_err.values < 0.15) & (~d.blended.values)
    sub = (np.arange(nsub) - (nsub - 1) / 2) * T_EXP / nsub
    ts = (tl[:, None] + sub[None, :]).ravel()
    Ss = np.repeat(S, nsub, axis=0); Os = np.repeat(O, nsub, axis=0)
    phase = np.degrees(np.arccos((S * O).sum(1)))
    return dict(jd=jd, t=tl, mag=d.mag.values, mag_err=d.mag_err.values, flux=flux, err=err, good=good, S=S, O=O, dist=dist,
                ts=ts, Ss=Ss, Os=Os, nsub=nsub, phase=phase, state=y, blended=d.blended.values)
