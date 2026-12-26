"""Step 9. First set of solutions -> data/inversion_modes.json: A best free-axis fit, B best with the opposite sense (pole > 150 deg away),
E next distinct one, C best mass-budget fit so far."""
import glob, json, math, os
import numpy as np, tumble as TB
OUT = os.environ.get("SEARCH_DIR", "data/search"); ang = lambda a, b: math.degrees(math.acos(np.clip(a @ b, -1, 1))); pole = lambda q: TB.unit(q[2][0], q[2][1])
free = sorted(((q["objective"], q["delta"], q["x"]) for f in glob.glob(OUT + "/refined_*.json") for q in json.load(open(f))), key=lambda q: q[0]); mass = []
for f in glob.glob(OUT + "/s5_[0-3].npz"): z = np.load(f); mass += [(float(c), float(d), x.tolist()) for c, d, x in zip(z["c"], z["d"], z["x"])]
A = free[0]; far = lambda q, *r: all(ang(pole(q), pole(a)) > 10 for a in r); B = next((q for q in free if ang(pole(q), pole(A)) > 150), free[-1]); E = next((q for q in free if far(q, A, B)), free[-1]); C = min(mass, key=lambda q: q[0])
json.dump({k: dict(model="mass" if k == "C" else "free", objective=q[0], delta=round(q[1] / 7.5) * 7.5, x=q[2]) for k, q in dict(A=A, B=B, C=C, E=E).items()}, open(os.environ.get("MODES_OUT", "data/inversion_modes.json"), "w"), indent=1); print({k: (round(q[0]), round(q[2][0] % 360), round(q[2][1])) for k, q in dict(A=A, B=B, C=C, E=E).items()})
