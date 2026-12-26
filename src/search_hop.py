"""Step 11. Search under the final likelihood, all wing angles: random hops + refinement from several starts.   search_hop.py mass|free worker seconds"""
import glob, json, math, os, sys, time
import numpy as np, posterior as Q
kind, w, sec = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]); OUT = os.environ.get("SEARCH_DIR", "data/search"); rng = np.random.default_rng(300 + w)
P = Q.Problem("C", dstep=15., half=12, M=dict(model=kind, delta=0., x=[0.] * (14 if kind == "mass" else 16))); T0 = time.time(); S = []
if kind == "mass":
    for f in glob.glob(OUT + "/s5_[0-3].npz"): z = np.load(f); S += [(c, np.append(x, (d + 180) % 360 - 180)) for c, d, x in zip(z["c"], z["d"], z["x"])]
    S.sort(key=lambda q: q[0]); S = [v for _, v in S[w::8][:3]]
for f in sorted(glob.glob(f"{OUT}/hop_{kind}_*.json")) + ([] if kind == "mass" else [f"{OUT}/start_{m}.json" for m in "ABE"]):
    q = json.load(open(f)); S.append(np.array(q["x"] + ([q["wing"]] if "wing" in q else [])))
S = S[w::3] + S[:w] if kind == "free" else S; cur = None; best = None; n = 0
wide = np.array([12, 12, 3, 60, 40, .05, 150, 40, .03, .08, .04, 6, 50, 90, 50.]) if kind == "mass" else np.array([15, 15, 15, 40, 60, .12, .1, .02, .03, 40, 120, .03, 40, 200, 50, 90, 50.])
def tidy(v):
    if kind == "mass": v[9:11] = np.clip(v[9:11], .5, .97)
    else: v[5] = np.clip(v[5], .47, .98) if v[5] < 1 else np.clip(v[5], 1.03, 1.9); v[6] = np.clip(v[6], 6.3, 7.1); v[7] = abs(v[7])
    return v


while time.time() - T0 < sec:
    if n < len(S): v = S[n].copy()
    else:                                  # hop: a third of the parameters move far, phases re-chosen among 25 draws
        base = (cur if rng.random() < .7 else best)[1]; c = []
        for _ in range(25): v = base + wide * rng.normal(size=len(wide)) * (rng.random(len(wide)) < .35); v[-1] = (v[-1] + 180) % 360 - 180; v = tidy(v); c.append((float((P.residual(np.clip(v, None, None)) ** 2).sum()), v))
        v = min(c, key=lambda q: q[0])[1]
    v[-1] = np.clip((v[-1] + 180) % 360 - 180, -179, 164); v[-3] = np.clip(v[-3], -15, 195); s = Q.refine(P, v, 7); r = (2 * s.cost, s.x); n += 1
    if best is None or r[0] < best[0]: best = r
    if cur is None or r[0] < cur[0] or rng.random() < math.exp(-(r[0] - cur[0]) / 12): cur = r
    json.dump(dict(objective=best[0], x=best[1].tolist(), hops=n), open(f"{OUT}/hop_{kind}_{w}.json", "w"))
