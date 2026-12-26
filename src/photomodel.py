"""Forward photometric model of Spektr-R: a faceted body with one material per part, shadowing and occultation by every
part, and a two-term BRDF (Lambert + Cook-Torrance microfacet with the GGX distribution).

Body frame: +X = boresight of the 10-m dish, Y = solar-wing axis, origin at the dish vertex.  Dimensions come from a dict
(data/structure.json, with source and uncertainty of each), so that they can be varied in the inversion.

Flux unit: m^2 of equivalent Lambert area, F / F_sun = X / (pi d^2).  A facet of area A adds
    diffuse   rho * A * ci * ce
    specular  F0  * A * pi * D(h) * G / 4          (Cook-Torrance f_s = D F G / (4 ci ce), times pi * ci * ce)
Fresnel's angle dependence is dropped: the half-angle never exceeds 27 deg here, where Schlick's term is below 2e-5.
The flux is linear in rho and F0 of each material; the roughness alpha enters D and G.
"""
import json, math
import numpy as np
from numba import njit, prange

MATERIALS = ["dish front", "gap-shield ring", "dish back film", "container film", "bus + hub film", "solar cells", "wing back", "white panels", "+Y side", "-Y side"]
NMAT = len(MATERIALS)
# columns: diffuse rho, specular F0 -> (low, high, prior centre, prior sigma); ranges from the optics review (README, "Materials")
PRIOR = {0: ((.05, .65, .35, .12), (.0, .60, .25, .12)), 1: ((.0, .6, .2, .15), (.0, .8, .4, .2)), 2: ((.0, .45, .15, .08), (.0, .65, .25, .12)),
         3: ((.0, .45, .15, .08), (.0, .65, .25, .12)), 4: ((.0, .45, .15, .08), (.0, .65, .25, .12)), 5: ((.0, .06, .02, .01), (.0, .12, .06, .02)),
         6: ((.0, .75, .20, .15), (.0, .25, .06, .05)), 7: ((.15, .85, .5, .15), (.0, .08, .04, .01)),
         # side plate + science-container end on each side: finish unknown, wide prior
         8: ((.0, 1., .4, .3), (.0, .4, .1, .1)), 9: ((.0, 1., .4, .3), (.0, .4, .1, .1))}


def geometry(path="data/structure.json", **over):
    g = {k: v["value"] for k, v in json.load(open(path))["geometry"].items()}
    g.update(over)
    return g


def _basis(n):
    r = np.array([0.0, 1.0, 0.0]) if abs(n[1]) < 0.9 else np.array([0.0, 0.0, 1.0])
    u = np.cross(r, n); u /= np.linalg.norm(u)
    return u, np.cross(n, u)


def build(g, delta=0.0, nring=8, nsec=32, hga_tilt=None):
    """Facets (P, N, A, mat) and occluders: dish (f, R), cylinders [base, axis, length, radius] (length -1: a sphere), plates [centre, normal, u, half u, half v, round].
    delta: wing angle about Y, cell-side normal (cos d, 0, sin d)."""
    P, N, A, M, cyl, plate = [], [], [], [], [], []
    def add(p, n, a, m):
        P.append(p + 1e-3 * n); N.append(n); A.append(a); M.append(m)
    f, R = g["f"], g["R"]; F = lambda q: (8 * math.pi * f * f / 3) * (1 + q * q / (4 * f * f)) ** 1.5; n0 = max(2, int(round(nring * .27)))
    edges = np.concatenate([np.linspace(0, g["r_disc"], n0 + 1), [g["r_ring"]], np.linspace(g["r_ring"], R, nring - n0 + 1)[1:]])
    for j, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        r = math.sqrt(0.5 * (a * a + b * b)); s = r / (2 * f); dA = (F(b) - F(a)) / nsec; ring = abs(a - g["r_disc"]) < 1e-9
        for k in range(nsec):
            ph = 2 * math.pi * (k + 0.5 * (j % 2)) / nsec; c, t = math.cos(ph), math.sin(ph); n = np.array([1.0, -s * c, -s * t]) / math.sqrt(1 + s * s)
            p = np.array([r * r / (4 * f), r * c, r * t]); add(p, n, dA, 1 if ring else 0); add(p, -n, dA, 2)
    def cylinder(b, ax, L, rad, mat, ns, nl, caps=(None, None), ph0=0.5, area=1.0):
        b, ax = np.asarray(b, float), np.asarray(ax, float); u, v = _basis(ax); cyl.append(np.concatenate([b, ax, [L, rad]]))
        if mat is None: return
        for k in range(ns):
            ph = 2 * math.pi * (k + ph0) / ns; n = math.cos(ph) * u + math.sin(ph) * v
            for i in range(nl): add(b + ax * L * (i + 0.5) / nl + rad * n, n, 2 * math.pi * rad * L / ns / nl * area, mat)
        for m, x, s in ((caps[0], 0.0, -1.0), (caps[1], L, 1.0)):
            if m is not None:
                for rr in (0.35355 * rad, 0.79057 * rad):
                    for k in range(4):
                        ph = 2 * math.pi * (k + 0.5) / 4; add(b + ax * x + rr * (math.cos(ph) * u + math.sin(ph) * v), s * ax, math.pi * rad * rad / 8, m)
    def flat(c, u, v, hu, hv, front, back, nu, nv, fill=1.0):
        c, u = np.asarray(c, float), np.asarray(u, float) / np.linalg.norm(u); v = np.asarray(v, float); v = v - (v @ u) * u; v /= np.linalg.norm(v); n = np.cross(u, v)
        plate.append(np.concatenate([c, n, u, [hu, hv, 0.0]]))
        for i in range(nu):
            for j in range(nv):
                p = c + u * hu * ((2 * i + 1) / nu - 1) + v * hv * ((2 * j + 1) / nv - 1); a = 4 * hu * hv / nu / nv * fill; add(p, n, a, front); add(p, -n, a, back)
    X, Y, Z = np.eye(3)
    cylinder([g["foc_x0"], 0, 0], X, g["foc_x1"] - g["foc_x0"], g["foc_r"], 3, 12, 3, (None, 7)); cylinder([g["feed_x0"], 0, 0], X, g["foc_x0"] - g["feed_x0"], g["feed_r"], 3, 12, 1, (3, 3))
    cylinder([g["hub_x0"], 0, 0], X, g["hub_x1"] - g["hub_x0"], g["hub_r"], 4, 16, 2, (4, None)); cylinder([g["sci_x"], -g["sci_hy"], 0], Y, 2 * g["sci_hy"], g["sci_r"], 4, 8, 3, (9, 8))
    cylinder([g["bus_x0"], 0, 0], X, g["bus_x1"] - g["bus_x0"], g["bus_w"] / 2 * 1.027, 4, 8, 2, (4, 4), 0.0)
    for sy in (1, -1):
        for sz in (1, -1):
            c = np.array([g["tank_x"], sy * g["tank_yz"], sz * g["tank_yz"]]); cyl.append(np.concatenate([c, [0, 0, 0, -1.0, g["tank_r"]]])); i = np.arange(24) + .5; z = 1 - i / 12; ph = math.pi * (1 + 5 ** .5) * i
            for zz, pp in zip(z, ph): n = np.array([zz, math.sqrt(1 - zz * zz) * math.cos(pp), math.sqrt(1 - zz * zz) * math.sin(pp)]); add(c + g["tank_r"] * n, n, 4 * math.pi * g["tank_r"] ** 2 / 24, 4)
    for k in range(3):                                             # six black bars from (r 1.15, X 0.04) to (r 0.46, X 4.05): shadows only
        for q in (-1, 1):
            lo = math.radians(-90 + 120 * k); hi = lo + q * math.radians(60); a = np.array([.09, 1.2 * math.cos(lo), 1.2 * math.sin(lo)]); b = np.array([4.05, .46 * math.cos(hi), .46 * math.sin(hi)]); L = np.linalg.norm(b - a); cylinder(a, (b - a) / L, L, g["strut_r"], None, 0, 0)
    d = math.radians(delta); t = np.array([-math.sin(d), 0, math.cos(d)]); hy = (g["wing_y1"] - g["wing_y0"]) / 2
    for sy in (1.0, -1.0): flat([g["wing_x"], sy * (g["wing_y0"] + hy), 0], Y, t, hy, g["wing_w"] / 2, 5, 6, 8, 2, g["wing_fill"])   # Y x t = (cos d, 0, sin d)
    flat([-1.70, 0, -1.27], Y, X, .95, .43, 7, 4, 4, 2, .977)                                                                       # -Z plates (outward -Z)
    for sy in (1, -1): flat([-1.56, sy * 1.28, -.515], Z if sy > 0 else X, X if sy > 0 else Z, .395 if sy > 0 else .56, .56 if sy > 0 else .395, 8 if sy > 0 else 9, 4, 2, 2)
    flat([4.705, 0, -.73], -Y, [-.49, 0, -.60], .27, .387, 7, 3, 2, 2)                                                              # cold radiator, centre facet
    for sy in (1, -1):
        q = np.array([[4.95, sy * .16, -.43], [4.95, sy * .37, -.27], [4.46, sy * .95, -.54], [4.46, sy * .38, -1.03]]); u = (q[1] + q[2] - q[0] - q[3]) / 2; v = (q[2] + q[3] - q[0] - q[1]) / 2
        if np.cross(u, v)[0] < 0: v = -v
        flat(q.mean(0), u, v, np.linalg.norm(u) / 2, .195 / np.linalg.norm(u), 7, 3, 2, 2)
    if g["hga_r"] > 0:
        b = math.radians(g["hga_tilt"] if hga_tilt is None else hga_tilt); n = np.array([-math.cos(b), 0, math.sin(b)]); c = np.array([g["hga_px"], 0, g["hga_pz"]]) + g["hga_arm"] * n; u, v = _basis(n)
        plate.append(np.concatenate([c, n, u, [g["hga_r"], g["hga_r"], 1.0]]))
        for rr in (0.35355, 0.79057):
            for k in range(8):
                ph = 2 * math.pi * (k + 0.5) / 8; p = c + g["hga_r"] * rr * (math.cos(ph) * u + math.sin(ph) * v); add(p, n, math.pi * g["hga_r"] ** 2 / 16, 7); add(p, -n, math.pi * g["hga_r"] ** 2 / 16, 4)
    return (np.array(P), np.array(N), np.array(A), np.array(M, np.int64), np.array([f, R]), np.array(cyl), np.array(plate))


@njit(cache=True)
def blocked(px, py, pz, dx, dy, dz, dish, cyl, plate):
    """Does the ray p + t d (t > 0) meet any part?  p is lifted 1 mm off its own surface."""
    f = dish[0]; R2 = dish[1] ** 2
    a = dy * dy + dz * dz; b = 2 * (py * dy + pz * dz) - 4 * f * dx; c = py * py + pz * pz - 4 * f * px
    if a < 1e-12:
        if abs(b) > 1e-12:
            t = -c / b
            if t > 0 and (py + t * dy) ** 2 + (pz + t * dz) ** 2 < R2: return True
    else:
        q = b * b - 4 * a * c
        if q >= 0:
            q = math.sqrt(q)
            for t in ((-b - q) / (2 * a), (-b + q) / (2 * a)):
                if t > 0 and (py + t * dy) ** 2 + (pz + t * dz) ** 2 < R2: return True
    for k in range(cyl.shape[0]):
        C = cyl[k]; ox, oy, oz = px - C[0], py - C[1], pz - C[2]
        if C[6] < 0:                                  # sphere (tank): centre, radius
            b = ox * dx + oy * dy + oz * dz; c = ox * ox + oy * oy + oz * oz - C[7] ** 2
            if c < 0 or (b < 0 and b * b > c): return True
            continue
        da = dx * C[3] + dy * C[4] + dz * C[5]; oa = ox * C[3] + oy * C[4] + oz * C[5]
        # slab along the axis, then the infinite cylinder: overlap of the two t intervals (caps included)
        if abs(da) < 1e-12:
            if oa < 0 or oa > C[6]: continue
            t0, t1 = -1e30, 1e30
        else:
            t0 = -oa / da; t1 = (C[6] - oa) / da
            if t0 > t1: t0, t1 = t1, t0
        ux, uy, uz = dx - da * C[3], dy - da * C[4], dz - da * C[5]; wx, wy, wz = ox - oa * C[3], oy - oa * C[4], oz - oa * C[5]
        a = ux * ux + uy * uy + uz * uz; b = ux * wx + uy * wy + uz * wz; c = wx * wx + wy * wy + wz * wz - C[7] ** 2
        if a < 1e-14:
            if c > 0: continue
        else:
            q = b * b - a * c
            if q < 0: continue
            q = math.sqrt(q); t0 = max(t0, (-b - q) / a); t1 = min(t1, (-b + q) / a)
        if t1 > max(t0, 0.0): return True
    for k in range(plate.shape[0]):
        C = plate[k]; dn = dx * C[3] + dy * C[4] + dz * C[5]
        if abs(dn) < 1e-9: continue
        t = ((C[0] - px) * C[3] + (C[1] - py) * C[4] + (C[2] - pz) * C[5]) / dn
        if t <= 0: continue
        x, y, z = px + t * dx - C[0], py + t * dy - C[1], pz + t * dz - C[2]
        u = x * C[6] + y * C[7] + z * C[8]
        v2 = x * x + y * y + z * z - u * u
        if C[11] > 0:
            if u * u + v2 < C[9] ** 2: return True
        elif abs(u) < C[9] and v2 < C[10] ** 2: return True
    return False


@njit(cache=True, parallel=True)
def basis(sb, ob, P, N, A, M, dish, cyl, plate, alpha):
    """sb, ob (T,3): Sun and observer in the body frame.  alpha (NMAT, K): K trial roughnesses per material.
    Returns (T, NMAT, 1 + K): diffuse and specular areas per unit rho and F0."""
    T = sb.shape[0]; K = alpha.shape[1]; out = np.zeros((T, NMAT, 1 + K))
    for t in prange(T):
        sx, sy, sz = sb[t]; ox, oy, oz = ob[t]
        hx, hy, hz = sx + ox, sy + oy, sz + oz; hn = math.sqrt(hx * hx + hy * hy + hz * hz); hx /= hn; hy /= hn; hz /= hn
        for i in range(P.shape[0]):
            ci = N[i, 0] * sx + N[i, 1] * sy + N[i, 2] * sz
            if ci <= 0: continue
            ce = N[i, 0] * ox + N[i, 1] * oy + N[i, 2] * oz
            if ce <= 0: continue
            if blocked(P[i, 0], P[i, 1], P[i, 2], sx, sy, sz, dish, cyl, plate): continue
            if blocked(P[i, 0], P[i, 1], P[i, 2], ox, oy, oz, dish, cyl, plate): continue
            m = M[i]; out[t, m, 0] += A[i] * ci * ce
            ch = N[i, 0] * hx + N[i, 1] * hy + N[i, 2] * hz
            for k in range(K):
                a2 = alpha[m, k] ** 2; q = ch * ch * (a2 - 1) + 1; D = a2 / (math.pi * q * q)
                G = 2 * ci * ce / (ce * math.sqrt(a2 + (1 - a2) * ci * ci) + ci * math.sqrt(a2 + (1 - a2) * ce * ce))   # Smith, height-correlated
                out[t, m, 1 + k] += A[i] * math.pi * D * G / 4
    return out


def mesh(g, delta, antenna):
    """Triangles for drawing the same body: (n,3,3) vertices, front and back material, from the occluders of `build`."""
    d, cyl, plate = build(dict(g, hga_r=0.0), delta, 4, 8)[4:]; T, F, K = [], [], []
    def quad(p, a, b): T.extend([(p[0], p[1], p[2]), (p[0], p[2], p[3])]); F.extend([a, a]); K.extend([b, b])
    f, R = g["f"], g["R"]; e = np.concatenate([np.linspace(0, g["r_disc"], 4), [g["r_ring"]], np.linspace(g["r_ring"], R, 7)[1:]]); ns = 54
    pt = lambda r, k: np.array([r * r / (4 * f), r * math.cos(2 * math.pi * k / ns), r * math.sin(2 * math.pi * k / ns)])
    for j in range(len(e) - 1):
        for k in range(ns): quad([pt(e[j], k), pt(e[j + 1], k), pt(e[j + 1], k + 1), pt(e[j], k + 1)], 1 if abs(e[j] - g["r_disc"]) < 1e-9 else 0, 2)
    mats = [3, 3, 4, 4, 4] + [4] * 4 + [10] * 6                       # container, feed, hub, science container, bus, tanks, struts
    for C, m in zip(cyl, mats):
        b, a, L, r = C[:3], C[3:6], C[6], C[7]
        if L < 0:
            w = lambda i, j: b + r * np.array([math.cos(math.pi * i / 8), math.sin(math.pi * i / 8) * math.cos(math.pi * j / 8), math.sin(math.pi * i / 8) * math.sin(math.pi * j / 8)])
            for i in range(8):
                for j in range(16): quad([w(i, j), w(i + 1, j), w(i + 1, j + 1), w(i, j + 1)], m, m)
            continue
        u, v = _basis(a); n = 8 if m == 10 else 24
        q = [r * (math.cos(2 * math.pi * k / n) * u + math.sin(2 * math.pi * k / n) * v) for k in range(n + 1)]
        for k in range(n):
            quad([b + q[k], b + q[k + 1], b + a * L + q[k + 1], b + a * L + q[k]], m, m); side = abs(a[1]) > .9
            T.append((b, b + q[k + 1], b + q[k])); F.append(9 if side else m); K.append(m); T.append((b + a * L, b + a * L + q[k], b + a * L + q[k + 1])); F.append(8 if side else 7 if m == 3 and L > .9 else m); K.append(m)
    pm = [(5, 6), (5, 6), (7, 4), (8, 4), (9, 4), (7, 3), (7, 3), (7, 3)]
    def rect(C, a, b, x0=-1.0, x1=1.0):
        c, n, u = C[:3], C[3:6], C[6:9]; v = np.cross(n, u); quad([c + u * C[9] * x0 - v * C[10], c + u * C[9] * x1 - v * C[10], c + u * C[9] * x1 + v * C[10], c + u * C[9] * x0 + v * C[10]], a, b)
    for C, (a, b) in zip(plate, pm):
        if a == 5:
            for k in range(4): rect(C, a, b, -1 + k * .5 + .0075, -1 + (k + 1) * .5 - .0075)
        else: rect(C, a, b)
    n = np.asarray(antenna, float); c = np.array([g["hga_px"], 0, g["hga_pz"]]) + g["hga_arm"] * n; u, v = _basis(n); r = g["hga_r"]
    for k in range(32):
        a, b = 2 * math.pi * k / 32, 2 * math.pi * (k + 1) / 32; T.append((c - .2 * n, c + r * (math.cos(a) * u + math.sin(a) * v), c + r * (math.cos(b) * u + math.sin(b) * v))); F.append(7); K.append(4)
    for a, b in ((np.array([g["hga_px"], 0, 1.0]), np.array([g["hga_px"], 0, g["hga_pz"]])), (np.array([g["hga_px"], 0, g["hga_pz"]]), c - .2 * n)):
        w = (b - a) / np.linalg.norm(b - a); u, v = _basis(w)
        for k in range(6):
            p, q = [.05 * (math.cos(2 * math.pi * j / 6) * u + math.sin(2 * math.pi * j / 6) * v) for j in (k, k + 1)]; quad([a + p, a + q, b + q, b + p], 10, 10)
    for s in (1, -1):
        for z in (-.25, .25):
            a, b = np.array([g["wing_x"], s * .95, z]), np.array([g["wing_x"], s * g["wing_y0"], 0]); h = np.array([.04, 0, 0]); quad([a - h, a + h, b + h, b - h], 10, 10)
    return np.array(T), np.array(F), np.array(K)
