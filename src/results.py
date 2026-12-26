"""Derived quantities of the posterior samples, shared by the figures, the tables and the 3D page.

  src/results.py          -> data/posterior_summary.json and a table on the screen
"""
import json, math, sys
import numpy as np
import tumble as TB, photomodel as PM, invert as IV, posterior as Q

LABEL = {"A": "best fit, free axis", "B": "free axis, opposite sense", "C": "mass budget, turn about Z", "D": "mass budget, opposite sense", "E": "free axis, other pole"}
AREA = {}


def attitude(P, v, k, ts, dt=2.0):
    p = dict(zip(P.names, v)); p["dec"] = float(np.clip(p["dec"], -90, 90)); return (IV.attitude if P.model == "free" else IV.attitude_full)(p, k, ts, dt)


def ang(a, b): return np.degrees(np.arccos(np.clip(a @ b, -1, 1)))


def derive(P, v):
    """Pole, light-curve period, turning axis in the body, dish axis against the angular momentum, wobble."""
    p = dict(zip(P.names, v)); L = TB.unit(p["ra"], p["dec"]); o = dict(ra=p["ra"] % 360, dec=p["dec"]); e = TB.ECL @ L; o["lam"], o["bet"] = math.degrees(math.atan2(e[1], e[0])) % 360, math.degrees(math.asin(e[2]))
    for k, span in ((1, 10190.), (2, 3440.)):
        t = np.arange(0, span, 6.0); R = attitude(P, v, k, t, 3.0); x = R[:, :, 0]; F = TB.frame_from_axis(L); a = np.unwrap(np.arctan2(x @ F[:, 1], x @ F[:, 0])); o[f"P{k}"] = abs(2 * math.pi / np.polyfit(t, a, 1)[0])
        l = np.einsum("tij,i->tj", R, L); d = np.degrees(np.arccos(np.clip(l[:, 0], -1, 1))); m = l.mean(0); m /= np.linalg.norm(m)
        o[f"wob{k}"] = float(np.degrees(np.arccos(np.clip(l @ m, -1, 1))).max())
        if k == 1: o.update(dishL=float(np.median(d)), dishL_lo=d.min(), dishL_hi=d.max(), wob=float(np.degrees(np.arccos(np.clip(l @ m, -1, 1))).max()), axX=ang(m, np.array([1., 0, 0])), axY=ang(m, np.array([0, 1., 0])), axZ=ang(m, np.array([0, 0, 1.])), axis=m)
    o["dP"] = o["P2"] - o["P1"]; q0, w0, I, B = attitude(P, v, 1, None); o["I1"], o["I2"], o["I3"] = I; o["delta"] = (p["delta"] + 180) % 360 - 180; return o


def reflect(x):
    """Diffuse and glossy reflectance per material from the table columns; last column = antenna front."""
    return {m: (x[3 * i], x[3 * i + 1] + x[3 * i + 2]) for i, m in enumerate(PM.MATERIALS)} | {"antenna front": (x[-1], 0.0)}


def curve(P, v, x, k, t, nsub=1, texp=0.0):
    """Model flux (m^2) at times t of night k: tables + antenna."""
    m = P.N[k - 1]; z = np.load(f"data/lc_night{k}.npz"); sub = (np.arange(nsub) - (nsub - 1) / 2) * texp / nsub; ts = (np.asarray(t)[:, None] + sub).ravel(); f = lambda a: np.stack([np.interp(ts, z["t"], a[:, j]) for j in range(3)], 1)
    keep = m.ts, m.S, m.O, m.nsub, P.N; m2 = type("N", (), {})(); m2.ts, m2.S, m2.O, m2.nsub = ts, f(z["S"]), f(z["O"]), nsub
    P.N = [m2 if j == k - 1 else type("N", (), dict(ts=np.zeros(1), S=np.ones((1, 3)), O=np.ones((1, 3)), nsub=1))() for j in range(2)]
    try: C = P.basis(v)
    finally: P.N = keep[4]
    return (C[:len(t)] if k == 1 else C[1:]) @ x


def to_mag(flux, dist): return TB.MAG_SUN - 2.5 * np.log10(np.maximum(flux, 1e-3) / (math.pi * (dist * 1e3) ** 2))


def chi2(P, v, x): r = (P.y - P.basis(v) @ x) / P.e; return float(r @ r), float(r[:P.n1] @ r[:P.n1]), float(r[P.n1:] @ r[P.n1:])


def best(P, z):
    v = z["best"][:-2]; return v, P.optimum(v)[1]


def summary(mode, n=300):
    P = Q.Problem(mode, half=2); z = np.load(f"data/posterior_{mode}.npz"); D = [derive(P, w[:-2]) for w in z["samples"][:n]]; v, x = best(P, z); b = derive(P, v); u = b["axis"]; o = {}
    for k in ("ra", "dec", "lam", "bet", "P1", "P2", "dP", "dishL", "wob", "axX", "axY", "axZ", "I1", "I2", "delta"):
        a = np.array([d[k] for d in D]); c = b[k]
        if k in ("ra", "lam", "delta"): a = (a - c + 180) % 360 - 180 + c
        o[k] = [float(q) for q in np.percentile(a, [50, 2.5, 97.5])]
    R = z["reflectance"]; names_ = PM.MATERIALS + ["antenna front"]
    for i, m in enumerate(names_):
        d = R[:, 3 * i] if i < PM.NMAT else R[:, -1]; g = R[:, 3 * i + 1] + R[:, 3 * i + 2] if i < PM.NMAT else 0 * d; o["rho " + m] = [float(q) for q in np.percentile(d, [50, 2.5, 97.5])]; o["F0 " + m] = [float(q) for q in np.percentile(g, [50, 2.5, 97.5])]; o["tot " + m] = [float(q) for q in np.percentile(d + g, [50, 2.5, 97.5])]
    c = chi2(P, v, x); s = np.exp(np.median(z["samples"][:, -2:], 0)); m_ = P.basis(v) @ x; rm = [float(1.086 * np.median(np.abs((P.y[q] - m_[q]) / np.maximum(m_[q], .3))) * 1.483) for q in P.sl]; o.update(chi2=c, rms=rm, npts=[P.n1, len(P.y) - P.n1], scale=s.tolist(), logp=float(z["logp"].max()), rhat=float(np.max(z["rhat"])), steps=int(z["steps"]), best={k: float(q) for k, q in b.items() if k != "axis"}, axis=u.tolist()); return o


if __name__ == "__main__":
    from multiprocessing import Pool
    ms = sys.argv[1:] or list("ABCDE")
    with Pool(4) as p: res = dict(zip(ms, p.map(summary, ms)))
    json.dump(res, open("data/posterior_summary.json", "w"), indent=1); f = lambda q, d: f"{q[0]:.{d}f} [{q[1]:.{d}f}, {q[2]:.{d}f}]"
    for m, o in res.items():
        print(f"\n{m} ({LABEL.get(m, m)}): chi2 {o['chi2'][0]:.0f} = {o['chi2'][1]:.0f}/{o['npts'][0]} + {o['chi2'][2]:.0f}/{o['npts'][1]}; error scale {o['scale'][0]:.2f}, {o['scale'][1]:.2f}; best log-posterior {o['logp']:.1f}; {o['steps']} steps, worst R-hat {o['rhat']:.2f}")
        print("  pole RA", f(o["ra"], 1), "Dec", f(o["dec"], 1), "| ecliptic", f(o["lam"], 1), f(o["bet"], 1), "| P1", f(o["P1"], 4), "P2", f(o["P2"], 4)); print("  dish axis to L", f(o["dishL"], 1), "| turning axis to X", f(o["axX"], 1), "Y", f(o["axY"], 1), "Z", f(o["axZ"], 1), "| wobble", f(o["wob"], 1), "| I", f(o["I1"], 2), f(o["I2"], 2), "| wings", f(o["delta"], 0))
        print("  total reflectance:", ", ".join(f"{k[4:]} {f(q, 2)}" for k, q in o.items() if k.startswith("tot ")))
