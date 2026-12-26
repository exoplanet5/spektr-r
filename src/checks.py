"""Tests that use nothing from the fit: flashes against the flat surfaces of the body, sunlit area against the orbit's radiation
pressure, and the radiation torque against the one needed for the spin-up.   src/checks.py [modes]  -> data/checks.json"""
import json, math, sys
import numpy as np
from astropy.time import Time
import dyn, tumble as TB, photomodel as PM, posterior as Q, results as RS


def flashes(P, v, rng, nperm=400, r0=1.5):
    z = np.load("data/lc_night1.npz"); L = np.load("data/lc_periods.npz"); t = z["t"]; fl = np.zeros(len(t), bool); fl[L["flashes"]] = True; ph = (t / 107.8038) % 1; H = z["S"] + z["O"]; H /= np.linalg.norm(H, axis=1)[:, None]
    ns = 41; ts = (t[:, None] + np.linspace(-10, 10, ns)).ravel(); hb = np.einsum("tji,tj->ti", RS.attitude(P, v, 1, ts), np.repeat(H, ns, 0)).reshape(len(t), ns, 3); p = dict(zip(P.names, v)); d = math.radians(p["delta"]); a, b = math.radians(p["ant_th"]), math.radians(p["ant_az"])
    flat = {"solar cells": (math.cos(d), 0, math.sin(d)), "wing back": (-math.cos(d), 0, -math.sin(d)), "-Z plates": (0, 0, -1), "+Y side": (0, 1, 0), "-Y side": (0, -1, 0), "radiator": (.774, 0, -.632), "radiator side +Y": (.77, .41, -.49), "radiator side -Y": (.77, -.41, -.49), "antenna": (math.cos(a), math.sin(a) * math.cos(b), math.sin(a) * math.sin(b)), "bus aft face": (-1, 0, 0), "+Z bus face": (0, 0, 1), "container end": (1, 0, 0)}
    out = {}
    for nm, c in (("A", .985), ("B", .755)):
        near = np.abs((ph - c + .5) % 1 - .5) < .1; F, U = np.where(near & fl)[0], np.where(near & L["mask"])[0]; allx = np.concatenate([F, U]); n = hb[F][:, ::5].reshape(-1, 3); hit = np.array([(np.einsum("ci,ti->ct", n, hb[i]) > math.cos(math.radians(r0))).any(1) for i in allx])
        lab = np.arange(len(allx)) < len(F); score = lambda q: hit[q].mean(0) - hit[~q].mean(0); s = score(lab); k = int(s.argmax()); null = np.array([score(rng.permutation(lab)).max() for _ in range(nperm)])
        g = sorted(((float(RS.ang(n[k], np.array(q, float))), m) for m, q in flat.items()))[:2]; out[nm] = dict(flash=f"{hit[lab, k].sum()}/{len(F)}", quiet=f"{hit[~lab, k].sum()}/{len(U)}", p=float((null >= s[k]).mean()), nearest=[f"{m} {a:.1f} deg" for a, m in g], normal=np.round(n[k], 3).tolist())
    return out


def sunlight(P, v, x, S, n=96):
    """Radiation on the turning body at 1 AU, averaged over one wobble period: sunlit projected area (m^2) and torque (N m, inertial)."""
    p = dict(zip(P.names, v)); B = PM.build(P.g, p["delta"], 8, 32); R = RS.attitude(P, v, 1, np.linspace(0, 717, n, endpoint=False)); com = np.array([-.16, 0, .02]); rho = np.array([x[3 * m] for m in B[3]]); F0 = np.array([x[3 * m + 1] + x[3 * m + 2] for m in B[3]]); area = 0.0; T = np.zeros(3)
    for r in R:
        u = r.T @ S; c = B[1] @ u; i = np.array([j for j in np.where(c > 0)[0] if not PM.blocked(*B[0][j], *u, *B[4:])]); area += (B[2][i] * c[i]).sum()
        F = -4.54e-6 * (B[2][i] * c[i])[:, None] * ((1 - F0[i])[:, None] * u + (2 * F0[i] * c[i] + 2 / 3 * rho[i])[:, None] * B[1][i]); T += r @ np.cross(B[0][i] - com, F).sum(0)
    return area / n, T / n


def run(mode):
    P = Q.Problem(mode); z = np.load(f"data/posterior_{mode}.npz"); v = z["best"][:-2]; o = dict(flash=flashes(P, v, np.random.default_rng(3)))
    x = P.optimum(v)[1]; d = RS.derive(P, v); L = TB.unit(d["ra"], d["dec"]); S = [np.load(f"data/lc_night{k}.npz")["S"].mean(0) for k in (1, 2)]; q = [sunlight(P, v, x, s / np.linalg.norm(s)) for s in S]; T = (q[0][1] + q[1][1]) / 2
    I3 = np.load("data/inertia_prior.npy")[:, 3]; w = [2 * math.pi / d[k] for k in ("P1", "P2")]; H = float(np.median(I3)) * w[0]; dL = I3 * (w[1] - w[0]); al = float(T @ L)
    o.update(area=[float(q[0][0]), float(q[1][0])], torque_needed=[float(a) for a in np.percentile(dL / (5.94 * 86400), [2.5, 50, 97.5])], torque_along=al, torque_across=float(np.linalg.norm(T - al * L)), pole_drift_deg_per_day=float(np.degrees(np.linalg.norm(T - al * L) / H * 86400))); return o


if __name__ == "__main__":
    from multiprocessing import Pool
    ms = sys.argv[1:] or list("ABCDE")
    with Pool(min(4, len(ms))) as p: res = dict(zip(ms, p.map(run, ms)))
    json.dump(res, open("data/checks.json", "w"), indent=1)
    for m, o in res.items():
        print(m, RS.LABEL.get(m, m)); [print(f"  flashes {k}: one body direction is crossed in {f['flash']} flash and {f['quiet']} quiet exposures, p = {f['p']:.3f}; nearest flat surface: {', '.join(f['nearest'])}") for k, f in o["flash"].items()]
        print(f"  sunlit area {o['area'][0]:.1f} m2 on 12-19 (orbit: Cr A = 56-62) | spin-up needs {o['torque_needed'][1]:.1e} N m along L, sunlight on this model gives {o['torque_along']:+.1e}; across L {o['torque_across']:.1e}: the pole drifts {o['pole_drift_deg_per_day']:.2f} deg/day")
