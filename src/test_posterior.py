"""Tests of the likelihood parts: GHK box probability against brute force, marginal likelihood against direct integration, tank occluder."""
import math; import numpy as np, posterior as Q, photomodel as PM; from scipy.stats import qmc, norm
r = np.random.default_rng(2); U = lambda n: qmc.Sobol(n, seed=1).random(256); e = []
for _ in range(20):
    n = 6; A = r.normal(size=(n, n)); S = A @ A.T / n + .1 * np.eye(n); m = r.normal(size=n) * .5; lo, hi = -.4 - r.random(n), .4 + r.random(n); X = m + r.normal(size=(400000, n)) @ np.linalg.cholesky(S).T; p = ((X > lo) & (X < hi)).all(1).mean(); e.append(Q.ln_box(np.linalg.cholesky(S), m, lo, hi, U(n)) - math.log(p))
print(f"box probability, 20 six-dimensional cases: rms difference in ln P from Monte Carlo {np.std(e):.3f}, largest {np.abs(e).max():.3f}")
q = np.array([1e-12, 1e-4, .02, .3, .5, .9, .999]); print("inverse normal, largest error", f"{max(abs(Q.ndtri(a) - norm.ppf(a)) for a in q):.1e}")
B = PM.build(PM.geometry(), 0, 8, 32); c = np.array([-1.85, .81, .81]); d = r.normal(size=(500, 3)); d /= np.linalg.norm(d, axis=1)[:, None]; none = np.array([4., 1e-9]); C = B[5][B[5][:, 6] < 0][:1]; k = C[0, :3]
print("tank: own surface blocked", sum(PM.blocked(*(k + .356 * u), *u, none, C, np.zeros((0, 12))) for u in d), "of 500; ray through the centre from outside blocked", all(PM.blocked(*(k + 2 * u), *(-u), none, C, np.zeros((0, 12))) for u in d))
