"""Step 10. Bring the chosen solutions to the final model, fit the correlated model error on all of them alike, compare them.
  prepare_posterior.py tables MODE...   build the tables (all threads)
  prepare_posterior.py refine MODE      -> data/search/final_<mode>.json (white noise)
  prepare_posterior.py noise            -> data/noise_model.json (one kernel per night, best on average over the solutions)
  prepare_posterior.py compare MODE     refit with the correlated noise; writes the starting point of the chains"""
import json, math, os, sys
import numpy as np
from scipy.optimize import minimize
import posterior as Q, invert as IV

OUT = os.environ.get("SEARCH_DIR", "data/search"); what, ms = sys.argv[1], sys.argv[2:]; PER = [(107.803, 717.5), (106.963, 711.9)]


def residuals(P, v): C, x, _ = P.optimum(v); return [(n.y - C[s] @ x) / n.e for n, s in zip(P.N, P.sl)]


if what == "tables": [Q.Problem(m) for m in ms]
if what == "refine":
    P = Q.Problem(ms[0]); P.set_noise(None); v = P.x0.copy()
    if P.model == "free": s = min((Q.refine(P, w, 14) for w in Q.tie_nights(P, v)), key=lambda s: s.cost)
    else: s = Q.refine(P, v, 20)
    r = residuals(P, s.x); json.dump(dict(model=P.model, delta=float(P.x0[-1]), x=s.x[:-1].tolist(), wing=float(s.x[-1]), objective=float(2 * s.cost), chi2=[float(q @ q) for q in r], res=[q.tolist() for q in r]), open(f"{OUT}/final_{ms[0]}.json", "w")); print(ms[0], f"objective {2 * s.cost:.1f} chi2 {r[0] @ r[0]:.0f} + {r[1] @ r[1]:.0f}", dict(zip(P.names, s.x.round(2).tolist())), flush=True)
if what == "noise":
    F = {m: json.load(open(f"{OUT}/final_{m}.json")) for m in ms}; N = [IV.Night(np.load(f"data/lc_night{k}.npz"), 1, .03) for k in (1, 2)]; out = []
    def nll(q, k, r):
        a, lr, lw, s = np.exp(q); L = np.linalg.cholesky(s * s * (np.eye(len(r)) + Q.kernel(N[k].t, a, lr, lw, *PER[k]))); z = np.linalg.solve(L, r); return .5 * z @ z + np.log(np.diag(L)).sum()
    pri = lambda q: .5 * ((q[1] - math.log(.4)) / .8) ** 2 + .5 * ((q[2] - math.log(.7)) / .8) ** 2 + .5 * (q[3] / .3) ** 2
    for k in (0, 1):
        R = [np.array(f["res"][k]) for f in F.values()]; o = minimize(lambda q: np.mean([nll(q, k, r) for r in R]) + pri(q), np.log([.6, .4, .7, .9]), method="Nelder-Mead", options=dict(maxiter=140, xatol=.02, fatol=.05)); a, lr, lw, s = np.exp(o.x); out.append([float(a), float(lr), float(lw), *PER[k]])
        print(f"night {k + 1}: amplitude {a:.2f} of the errors, correlation lengths {lr:.2f} (turn), {lw:.2f} (wobble), scale {s:.2f}; gain in ln L over white noise:", {m: round(float(min(.5 * r @ r / q * 1 + len(r) * .5 * math.log(q) for q in [r @ r / len(r)]) - nll(o.x, k, r)), 1) for m, r in zip(F, R)})
    json.dump(out, open("data/noise_model.json", "w"))
if what == "compare":
    m = ms[0]; F = json.load(open(f"{OUT}/final_{m}.json")); P = Q.Problem(m, M=dict(model=F["model"], delta=F["delta"], x=F["x"])); v = np.append(F["x"], F["wing"]); s = Q.refine(P, v, 14); w = np.append(s.x, [0., 0.]); lp = max((P.logp(np.append(s.x, [a, b])), a, b) for a in (-.15, -.05, .05) for b in (-.15, -.05, .05)); r = residuals(P, s.x)
    json.dump(dict(model=F["model"], delta=F["delta"], wing=float(s.x[-1]), objective=float(2 * s.cost), logp=float(lp[0]), chi2=[float(q @ q) for q in r], x=s.x[:-1].tolist()), open(f"{OUT}/start_{m}.json", "w")); d = dict(zip(P.names, s.x)); print(f"{m}: ln posterior {lp[0]:.1f}, white chi2 {r[0] @ r[0]:.0f} + {r[1] @ r[1]:.0f}, pole ({d['ra'] % 360:.1f}, {d['dec']:+.1f}), wing {d['delta']:.0f}", flush=True)
