"""How far the ranking of the solutions depends on the noise model, and a strict convergence test (every walker its own chain)."""
import glob, json, math, sys
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize
import posterior as Q
PER = [(107.803, 717.5), (106.963, 711.9)]


def lnl(r, t, q, per): a, lr, lw, s = np.exp(q); L = np.linalg.cholesky(s * s * (np.eye(len(r)) + Q.kernel(t, a, lr, lw, *per))); z = np.linalg.solve(L, r); return -.5 * z @ z - np.log(np.diag(L)).sum()


def one(m):
    P = Q.Problem(m); z = np.load(f"data/posterior_{m}.npz"); v = z["best"][:-2]; C, x, _ = P.optimum(v); out = dict(white=0., own=0., shared=0.); lo = np.log([.05, .08, .2, .3])
    noise = json.load(open("data/noise_model.json")); K = {}
    for k, (n, s) in enumerate(zip(P.N, P.sl)):
        r = (n.y - C[s] @ x) / n.e; out["white"] += -.5 * len(r) * math.log((r @ r) / len(r)) - .5 * len(r); f = lambda q: -lnl(r, n.t, np.maximum(q, lo), PER[k]) + .5 * ((q[1] - math.log(.4)) / .8) ** 2 + .5 * ((q[2] - math.log(.7)) / .8) ** 2
        o = minimize(f, np.log([noise[k][0], noise[k][1], noise[k][2], .75]), method="Nelder-Mead", options=dict(maxiter=130, xatol=.03, fatol=.1)); out["own"] += -o.fun; q0 = np.log(noise[k][:3]); out["shared"] += max(lnl(r, n.t, [*q0, math.log(s)], PER[k]) for s in np.linspace(.6, .95, 15)); K[f"own kernel night {k + 1}"] = np.exp(o.x).round(2).tolist()
    W = []
    for f in sorted(glob.glob(f"data/posterior_{m}_[0-9].npz")):
        c = np.load(f)["chain"]; c = c[int(.4 * len(c)):]; h = len(c) // 2; g = np.concatenate([c[:h], c[h:2 * h]], 1); W.append(g)
    g = np.concatenate([a[:min(len(b) for b in W)] for a in W], 1); mu, va = g.mean(0), g.var(0, ddof=1); rh = np.sqrt((va.mean(0) * (1 - 1 / len(g)) + mu.var(0, ddof=1)) / va.mean(0)); med = [np.median(np.load(f)["chain"][int(.4 * len(np.load(f)["chain"])):].reshape(-1, g.shape[2]), 0) for f in sorted(glob.glob(f"data/posterior_{m}_[0-9].npz"))]
    sd = g.reshape(-1, g.shape[2]).std(0); return m, out, K, rh, (np.abs(med[0] - med[1]) / sd if len(med) > 1 else None), P.names


if __name__ == "__main__":
    with Pool(5) as p: R = p.map(one, "ABCDE")
    A = R[0][1]; print("ln likelihood of each solution relative to the best fit A:")
    for m, o, K, rh, d, nm in R: print(f"  {m}: white noise {o['white'] - A['white']:+6.1f} | shared correlated noise {o['shared'] - A['shared']:+6.1f} | noise fitted to each solution {o['own'] - A['own']:+6.1f}   {K}")
    for m, o, K, rh, d, nm in R: print(f"  {m}: walker R-hat median {np.median(rh):.2f}, worst {rh.max():.2f}, pole {rh[0]:.2f} {rh[1]:.2f}" + ("" if d is None else f"; two ensembles: medians differ by {np.median(d):.2f} sd typically, {d.max():.2f} at most"))
