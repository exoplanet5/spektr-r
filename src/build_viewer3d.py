"""tumbling_3d.html: both nights and the main solutions, drawn with the fitted body and reflectances.  Needs data/posterior_*.npz."""
import json, math, sys
import numpy as np
from astropy.time import Time
import tumble as TB, photomodel as PM, posterior as Q, results as RS

ORDER = "ABECD"
NOTE = {"A": "Best fit when the body may turn about any axis. Its axis lies near the wing axis, where an intact spacecraft could not turn steadily, so the azimuth of the body about the dish axis is not trustworthy. Two other free-axis solutions fit equally well.",
        "B": "Fits as well as the best fit, turning the opposite way: the light curves do not decide the sense of rotation.", "E": "Fits as well as the best fit, with the pole further north.", "C": "Moments of inertia held to the mass budget: a turn about Z, the stable axis. Physically the expected motion, but it fits clearly less well (ln likelihood 18-22 lower).", "D": "Mass budget, turning the opposite way."}


def solution(mode):
    P = Q.Problem(mode); z = np.load(f"data/posterior_{mode}.npz"); v, x = RS.best(P, z); p = dict(zip(P.names, v)); d = RS.derive(P, v); s = RS.summary(mode, 200); out = dict(att=[], curve=[], L=TB.unit(p["ra"], p["dec"]).tolist()); f = lambda q, n: f"{q[0]:.{n}f} ({q[1]:.{n}f} – {q[2]:.{n}f})"
    for k, dt in ((1, 3.0), (2, 2.0)):
        q0, w0, I, B = RS.attitude(P, v, k, None); out["att"].append(dict(q0=q0.tolist(), w0=w0.tolist(), I=I.tolist(), B=B.ravel().tolist())); n = np.load(f"data/lc_night{k}.npz"); t = np.arange(-12, n["t"][-1] + 12, dt); dist = np.interp(t, n["t"], n["dist"]); r = z["reflectance"]
        band = np.array([RS.to_mag(RS.curve(P, z["samples"][i][:-2], r[i], k, t), dist) for i in range(40)]); lo, hi = np.percentile(band, [5, 95], 0); fit = RS.curve(P, v, x, k, n["t"], 8 if k == 1 else 4, float(n["texp"])); res = (n["flux"] - fit) / np.hypot(n["err"], .03 * np.maximum(n["flux"], .5)) / s["scale"][k - 1]
        g = lambda a: np.round(np.nan_to_num(a, nan=99.), 2).tolist(); out["curve"].append(dict(t0=float(t[0]), dt=dt, m=g(RS.to_mag(RS.curve(P, v, x, k, t), dist)), lo=g(lo), hi=g(hi), fit=g(RS.to_mag(fit, n["dist"])), res=g(res)))
    a, b = math.radians(p["ant_th"]), math.radians(p["ant_az"]); T, F, K = PM.mesh(P.g, p["delta"], [math.cos(a), math.sin(a) * math.cos(b), math.sin(a) * math.sin(b)]); out["mesh"] = dict(v=np.round(T.ravel() * 1000).astype(int).tolist(), f=F.tolist(), k=K.tolist()); out["alb"] = np.round(np.vstack([x[:30].reshape(10, 3), [.05, .02, 0]]).ravel(), 4).tolist()
    out["name"] = RS.LABEL[mode] + f" · pole RA {s['ra'][0] % 360:.0f}°, Dec {s['dec'][0]:+.0f}°"; out["note"] = NOTE[mode]
    out["table"] = [["typical residual (19 Dec / 25 Dec)", f"{s['rms'][0]:.2f} / {s['rms'][1]:.2f} mag"], ["turn period 19 Dec / 25 Dec", f"{s['P1'][0]:.3f} s / {s['P2'][0]:.3f} s"], ["angular momentum RA", f(s["ra"], 1) + "°"], ["angular momentum Dec", f(s["dec"], 1) + "°"], ["dish axis to angular momentum", f(s["dishL"], 1) + "°"], ["turning axis to +X / +Y / +Z", f"{s['axX'][0]:.0f}° / {s['axY'][0]:.0f}° / {s['axZ'][0]:.0f}°"], ["largest wobble", f(s["wob"], 1) + "°"],
                    ["moments of inertia", f"{s['I1'][0]:.2f} : {s['I2'][0]:.2f} : 1"], ["reflectance, dish front", f(s["tot dish front"], 2)], ["reflectance, dish back", f(s["tot dish back film"], 2)], ["brackets", "95 % credible interval within this solution"]]
    return out


def nights():
    out = []; L = np.load("data/lc_periods.npz")
    for k, jd0, lab in ((1, 2461394.2117949305, "2026-12-19 · 480 × 20 s"), (2, 2461400.1893459605, "2026-12-25 · 379 × 8 s")):
        n = np.load(f"data/lc_night{k}.npz"); m = RS.to_mag(n["flux"], n["dist"]); good = np.isfinite(m) & np.isfinite(n["err"]); use = n["mask"] if k == 1 else n["good"]; kind = np.where(use, 0, 2)
        if k == 1: kind[L["flashes"]] = 1
        ph = math.degrees(math.acos(float(n["S"][len(n["S"]) // 2] @ n["O"][len(n["O"]) // 2]))); P = {1: 107.803, 2: 106.963}[k]
        out.append(dict(t=np.round(n["t"], 1).tolist(), mag=np.round(np.where(good, m, 99), 2).tolist(), err=np.round(np.minimum(np.where(good, 1.086 * n["err"] / np.maximum(n["flux"], 1e-3), 0), 1.5), 2).tolist(), kind=np.where(good, kind, 2).tolist(), texp=float(n["texp"]), tmax=float(n["t"][-1]), utc0=Time(jd0, format="jd", scale="utc").isot + "Z", P=P,
                        S=[n["S"][0].tolist(), n["S"][-1].tolist()], O=[n["O"][0].tolist(), n["O"][-1].tolist()], label=f"{lab} · range {np.median(n['dist']):,.0f} km · phase angle {ph:.1f}° · turn period {P:.3f} s"))
    return out


if __name__ == "__main__":
    from multiprocessing import Pool
    ms = [m for m in (sys.argv[1] if len(sys.argv) > 1 else ORDER)]
    with Pool(min(4, len(ms))) as p: sol = p.map(solution, ms)
    out = sys.argv[2] if len(sys.argv) > 2 else "tumbling_3d.html"; html = open("src/viewer3d_template.html").read().replace("/*DATA*/", json.dumps(dict(night=nights(), sol=sol), separators=(",", ":"), ensure_ascii=False)); open(out, "w").write(html); print(f"wrote {out} ({len(html) / 1e3:.0f} kB)")
