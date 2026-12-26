"""Step 8. Refine the distinct solutions of the wobble search on equal terms: wing angle and antenna pointing free, one wobble for both nights.
  refine_modes.py worker workers count   -> SEARCH_DIR/refined_<worker>.json"""
import json, math, sys
import numpy as np
import posterior as Q, results as RS, rank_search as RK

w, nw, count = map(int, sys.argv[1:4]); rng = np.random.default_rng(w); out = []
for i, ((c, d, x), u, e) in list(enumerate(RK.ranked()[1][:count]))[w::nw]:
    P = Q.Problem("x", half=1, M=dict(model="free", delta=d, x=list(map(float, x)) + [90., 329.])); P.set_noise(None); f = lambda v: float((P.residual(v) ** 2).sum()); s0 = []
    for v in Q.tie_nights(P, P.x0, 2): s0.append(min((np.concatenate([v[:-3], [math.degrees(math.acos(rng.uniform(-1, 1))), rng.uniform(0, 360), d]]) for _ in range(30)), key=f))
    s = min((Q.refine(P, v, 12) for v in s0), key=lambda s: s.cost); v = s.x; D = RS.derive(P, v)
    out.append(dict(start=float(c), objective=float(2 * s.cost), delta=float(v[-1]), x=v[:-1].tolist(), ra=D["ra"], dec=D["dec"], axX=float(D["axX"]), axY=float(D["axY"]), axZ=float(D["axZ"]))); json.dump(out, open(f"{RK.OUT}/refined_{w}.json", "w"))
