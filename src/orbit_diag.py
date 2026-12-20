"""Per-orbit diagnostics of a geocentric trajectory: perigee/apogee table, elements in the Moon's
orbit plane, Kozai integral, lunar encounters and the Moon-phase angle at apogee (resonance test)."""
import numpy as np
from scipy.signal import argrelmin, argrelmax
from astropy.time import Time
import dyn

P_MOON = 27.321661          # sidereal month, d
A_MOON = 384400.0


def _refine(t, f, k, sign):
    """Parabolic refinement of an extremum of f at index k -> (t, f)."""
    y0, y1, y2 = f[k - 1], f[k], f[k + 1]
    den = y0 - 2 * y1 + y2
    d = 0.5 * (y0 - y2) / den if den != 0 else 0.0
    return t[k] + d * (t[k + 1] - t[k]), y1 - 0.25 * (y0 - y2) * d


def moon_frame(jd):
    """Unit vectors of the Moon's osculating orbit plane: x to Moon, z = orbit normal. (N,3) each."""
    rm, vm = dyn.moon_geo(jd)
    rm, vm = rm.T, vm.T
    z = np.cross(rm, vm); z /= np.linalg.norm(z, axis=1)[:, None]
    x = rm / np.linalg.norm(rm, axis=1)[:, None]
    return x, np.cross(z, x), z, rm, vm


def elements_moonplane(jd, y):
    """Osculating elements with the Moon's orbit plane as reference: I, node longitude and argument
    of perigee measured in/with respect to that plane (deg); plus equatorial elements."""
    r, v = y[:, :3], y[:, 3:6]
    el = dyn.elements(r, v)
    x, yv, z, rm, vm = moon_frame(jd)
    h = np.cross(r, v); hn = np.linalg.norm(h, axis=1)
    cosI = (h * z).sum(1) / hn
    ev = np.cross(v, h) / dyn.GM_E - r / np.linalg.norm(r, axis=1)[:, None]
    node = np.cross(z, h); nn = np.linalg.norm(node, axis=1)
    node /= nn[:, None]
    cw = (node * ev).sum(1) / el["e"]
    sw = (np.cross(node, ev) * h).sum(1) / hn / el["e"]
    el["I_moon"] = np.degrees(np.arccos(np.clip(cosI, -1, 1)))
    el["w_moon"] = np.degrees(np.arctan2(sw, cw)) % 360
    el["kozai"] = np.sqrt(np.clip(1 - el["e"] ** 2, 0, None)) * cosI
    # longitude of the apogee direction relative to the Moon, measured in the Moon's plane
    ap = -ev / el["e"][:, None]
    el["apo_lon_rel_moon"] = np.degrees(np.arctan2((ap * yv).sum(1), (ap * x).sum(1))) % 360
    el["apo_lat_moon"] = np.degrees(np.arcsin(np.clip((ap * z).sum(1), -1, 1)))
    # node longitude in the Moon's plane, counted from the Moon plane's own ascending node on the equator
    xe = np.cross(np.array([0.0, 0.0, 1.0]), z); xe /= np.linalg.norm(xe, axis=1)[:, None]
    el["node_moon"] = np.degrees(np.arctan2((node * np.cross(z, xe)).sum(1), (node * xe).sum(1))) % 360
    eps = np.radians(23.4392911)
    el["i_ecl"] = np.degrees(np.arccos((-np.sin(eps) * h[:, 1] + np.cos(eps) * h[:, 2]) / hn))
    el["tiss"] = A_MOON / el["a"] + 2 * cosI * np.sqrt(np.abs(el["a"] / A_MOON * (1 - el["e"] ** 2)))
    return el


def per_orbit(jd, y):
    """Table with one row per revolution (perigee k -> perigee k+1)."""
    r = np.linalg.norm(y[:, :3], axis=1)
    kp = argrelmin(r, order=48)[0]; kp = kp[(kp > 0) & (kp < len(r) - 1)]
    ka = argrelmax(r, order=48)[0]; ka = ka[(ka > 0) & (ka < len(r) - 1)]
    el = elements_moonplane(jd, y)
    rm, _ = dyn.moon_geo(jd); dM = np.linalg.norm(y[:, :3] - rm.T, axis=1)
    rows = []
    for a, b in zip(kp[:-1], kp[1:]):
        ta, qa = _refine(jd, r, a, -1); tb, qb = _refine(jd, r, b, -1)
        kk = ka[(ka > a) & (ka < b)]
        if len(kk) != 1:
            continue
        k = kk[0]
        tq, Q = _refine(jd, r, k, 1)
        s = slice(a, b + 1)
        km = a + np.argmin(dM[s])
        rows.append(dict(t_peri=ta, q=qa, t_apo=tq, Q=Q, P=tb - ta, a_mean=el["a"][s].mean(),
                         e_apo=el["e"][k], a_apo=el["a"][k], i_eq=el["i"][k], raan=el["raan"][k], argp=el["argp"][k],
                         I_moon=el["I_moon"][k], w_moon=el["w_moon"][k], node_moon=el["node_moon"][k], kozai=el["kozai"][k], i_ecl=el["i_ecl"][k],
                         tiss=el["tiss"][k], apo_lon=el["apo_lon_rel_moon"][k], apo_lat=el["apo_lat_moon"][k],
                         dmoon_min=dM[km], t_dmoon=jd[km], dmoon_apo=dM[k]))
    return {k: np.array([row[k] for row in rows]) for k in rows[0]}


def encounters(jd, y, dmax=200e3, zone=250e3):
    """Local minima of Moon distance below dmax; element changes measured between the two
    perigees that bracket the pass."""
    rm, vm = dyn.moon_geo(jd); rm, vm = rm.T, vm.T
    d = y[:, :3] - rm; dM = np.linalg.norm(d, axis=1)
    r = np.linalg.norm(y[:, :3], axis=1)
    kp = argrelmin(r, order=48)[0]
    el = elements_moonplane(jd, y)
    out = []
    for k in argrelmin(dM, order=72)[0]:
        if dM[k] > dmax or k < 1 or k > len(jd) - 2:
            continue
        t, dmin = _refine(jd, dM, k, -1)
        before = kp[kp < k]; after = kp[kp > k]
        if not len(before) or not len(after):
            continue
        a, b = before[-1], after[0]
        vrel = np.linalg.norm(y[k, 3:6] - vm[k])
        # ahead/behind: sign of (object - Moon) along the Moon's velocity
        along = (d[k] * vm[k]).sum() / np.linalg.norm(vm[k])
        out.append(dict(jd=t, utc=Time(t, format="jd", scale="tt").utc.iso[:16], d=dmin, vrel=vrel,
                        side="ahead of Moon" if along > 0 else "behind Moon", r_geo=r[k],
                        da=el["a"][b] - el["a"][a], de=el["e"][b] - el["e"][a], di=el["i"][b] - el["i"][a],
                        dI=el["I_moon"][b] - el["I_moon"][a], dq=r[b] - r[a], a0=el["a"][a], a1=el["a"][b]))
    return out
