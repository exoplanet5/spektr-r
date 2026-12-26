"""Distinct solutions of the wobble search (pole more than 10 deg apart, or a different body axis).   rank_search.py [count]"""
import glob, math, os, sys
import numpy as np, invert as IV, tumble as TB
OUT = os.environ.get("SEARCH_DIR", "data/search")


def ranked(limit=1e9):
    r = []
    for f in sorted(glob.glob(OUT + "/s2_real_*.npz")):
        z = np.load(f, allow_pickle=True); r += list(zip(z["c"], z["d"], z["x"]))
    r.sort(key=lambda q: q[0]); got = []; ang = lambda a, b: math.degrees(math.acos(np.clip(a @ b, -1, 1)))
    for c, d, x in r:
        p = dict(zip(IV.KEYS, x)); u = TB.unit(p["ra"], p["dec"]); a, b = np.radians([p["th3"], p["ph3"]]); e = np.array([math.cos(a), math.sin(a) * math.cos(b), math.sin(a) * math.sin(b)])
        if c > limit or any(ang(u, g[1]) < 10 and ang(e, g[2]) < 25 for g in got): continue
        got.append(((float(c), float(d), x), u, e))
    return r, got


if __name__ == "__main__":
    r, got = ranked(); print("fits", len(r))
    for (c, d, x), u, e in got[:int(sys.argv[1]) if len(sys.argv) > 1 else 14]:
        p = dict(zip(IV.KEYS, x)); print(f"chi2 {c:.0f} wing {d:+.0f} pole ({p['ra'] % 360:.0f},{p['dec']:+.0f}) turning axis to X/Y/Z {np.degrees(np.arccos(e)).round(0).astype(int).tolist()} I1 {p['i1']:.2f} ratio {p['ratio']:.2f} amp {p['amp']:.3f} P {p['P_1']:.3f} {p['P_2']:.3f}")
