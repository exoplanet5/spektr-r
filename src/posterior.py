"""Posterior of the attitude and reflectances for one solution (mode) of the two-night inversion.

  src/posterior.py A|B|C|E|synth seconds [ensemble]       -> data/posterior_<mode>[_<ensemble>].npz
Modes (data/inversion_modes.json): A best fit, B the opposite sense of rotation, C moments from the mass budget (turn about Z), E another
distinct solution.  synth: mode A's model + noise drawn from the noise model below, to test whether the errors are honest.
Noise: measurement errors with a 3 % floor, times a scale per night, plus model error that repeats with the turn and wobble phase
(Gaussian process, data/noise_model.json).  Without that term the same model error is counted once per turn.
The reflectances enter linearly and are integrated out exactly inside their limits (GHK); they are drawn again for the kept samples.
"""
import hashlib, json, math, os, sys, time
import numpy as np, emcee
from numba import njit
from scipy.optimize import least_squares
from scipy.stats import qmc
import photomodel as PM, invert as IV

ALPHA = (.2, .45); GRID = 6.0
STEP = {"free": [5, 5, 5, 5, 20, .05, .05, .01, .005, 5, 40, .01, 5, 20., 8, 8, 5], "mass": [5, 5, 5, 5, 5, .02, 20, 5, .02, .03, .03, 2., 8, 8, 5]}


FREE = [{"chi_2": "tau"}.get(k, k) for k in IV.KEYS]
_xy = np.load("data/inertia_xy.npy") if os.path.exists("data/inertia_xy.npy") else np.random.default_rng(0).normal(.8, .05, (99, 2)); MASS = (_xy.mean(0), np.linalg.inv(np.cov(_xy.T)))


def names(model): return (FREE if model == "free" else IV.FULL) + ["ant_th", "ant_az", "delta"]


@njit(cache=True)
def ndtri(p):                                   # inverse normal, Acklam's rational approximation
    a = (-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00); b = (-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01)
    c = (-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00); d = (7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00)
    if p < .02425: q = math.sqrt(-2 * math.log(max(p, 1e-300))); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    if p > .97575: q = math.sqrt(-2 * math.log(max(1 - p, 1e-300))); return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    q = p - .5; r = q * q; return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)


@njit(cache=True)
def ln_box(L, m, lo, hi, U):
    """ln P(lo < x < hi) for x ~ N(m, L L^T): GHK estimate with fixed quasi-random points U."""
    n = len(m); N = U.shape[0]; w = np.zeros(N); z = np.zeros(n)
    for k in range(N):
        s = 0.0
        for i in range(n):
            c = m[i]
            for j in range(i): c += L[i, j] * z[j]
            a = (lo[i] - c) / L[i, i]; b = (hi[i] - c) / L[i, i]; f = a > 0
            if f: a, b = -b, -a
            pa = .5 * math.erfc(-a / 1.4142135623730951); pb = .5 * math.erfc(-b / 1.4142135623730951); p = pb - pa
            if p < 1e-280: s = -1e9; break
            s += math.log(p); y = ndtri(pa + U[k, i] * p); z[i] = -y if f else y
        w[k] = s
    t = w.max(); return t + math.log(np.exp(w - t).mean())


class Problem:
    def __init__(self, mode, dstep=7.5, half=2, M=None):
        M = M or json.load(open("data/inversion_modes.json"))["A" if mode == "synth" else mode]
        self.mode, self.model, self.x0 = mode, M["model"], np.array(M["x"] + [M["delta"]]); self.names = names(self.model); self.g = PM.geometry()
        self.N = [IV.Night(np.load(f"data/lc_night{k}.npz"), n, .03) for k, n in ((1, 8), (2, 4))]
        self.nodes = M["delta"] + dstep * np.arange(-half, half + 1); self.dstep = dstep; al = np.tile(ALPHA, (PM.NMAT, 1)); g0 = dict(self.g, hga_r=0.)
        self.occ = PM.build(g0, M["delta"], 6, 16); self.tab = []; os.makedirs("data/tables", exist_ok=True)
        key = hashlib.md5(json.dumps([sorted(g0.items()), ALPHA, [round(n.phase, 6) for n in self.N], PM.MATERIALS, GRID, open(PM.__file__).read()], default=str).encode()).hexdigest()[:8]
        for d in self.nodes:                     # tables are kept on disk: the slow part of the start
            f = f"data/tables/{key}_{(d + 180) % 360 - 180:.1f}.npy"
            if not os.path.exists(f): b = PM.build(g0, d, 8, 32); t = f"{f[:-4]}.{os.getpid()}.tmp.npy"; np.save(t, np.stack([IV.make_table(b, n.phase, al, GRID) for n in self.N])); os.replace(t, f)
            self.tab.append(np.load(f))
        self.lo, self.hi, self.c, self.w = IV.columns(2); self.hi[16:18] = 0; self.c[16:18] = 0       # cell glints are flashes: masked, not fitted
        self.lo, self.hi, self.c, self.w = np.append(self.lo, 0.), np.append(self.hi, .85), np.append(self.c, .5), np.append(self.w, 25.)
        self.y = np.concatenate([n.y for n in self.N]); self.e = np.concatenate([n.e for n in self.N]); self.n1 = len(self.N[0].y); self.sl = (slice(0, self.n1), slice(self.n1, None)); self.wood = None
        self.free = self.hi > self.lo; self.U = qmc.Sobol(int(self.free.sum()), seed=1).random(256); self.set_noise(json.load(open("data/noise_model.json")) if os.path.exists("data/noise_model.json") else None)

    def set_noise(self, q):
        """Whitening matrix of each night: noise = e * (white + model error periodic in turn and wobble phase)."""
        self.W = []; self.ld = []
        for k, n in enumerate(self.N):
            K = np.eye(len(n.t)) if q is None else np.eye(len(n.t)) + kernel(n.t, *q[k]); L = np.linalg.cholesky(K); self.W.append(np.linalg.inv(L) / n.e[None, :]); self.ld.append(float(np.log(np.diag(L)).sum()))
        self.wy = [self.W[k] @ n.y for k, n in enumerate(self.N)]

    def normal(self, v, ls=(0., 0.)):
        """Normal equations of the reflectances (with prior) for whitened data; chi2 of zero reflectance."""
        C = self.basis(v); H = np.diag(self.w); g = self.w * self.c; y2 = float((self.w * self.c ** 2)[self.free].sum())
        for k, s in enumerate(self.sl): A = self.W[k] @ C[s]; f = math.exp(-2 * ls[k]); H = H + f * A.T @ A; g = g + f * A.T @ self.wy[k]; y2 += f * float(self.wy[k] @ self.wy[k])
        return C, H, g, y2

    def optimum(self, v, ls=(0., 0.)):
        C, H, g, y2 = self.normal(v, ls); x = IV.exact_solve(H, g, self.lo, self.hi, np.clip(self.c, self.lo, self.hi)); return C, x, float(x @ H @ x - 2 * g @ x + y2)

    def basis(self, v):
        p = dict(zip(self.names, v)); p["dec"] = float(np.clip(p["dec"], -90, 90)); u = np.clip((p["delta"] - self.nodes[0]) / self.dstep, 0, len(self.nodes) - 1.001); i = int(u); f = u - i
        a, b = math.radians(p["ant_th"]), math.radians(p["ant_az"]); n = np.array([math.cos(a), math.sin(a) * math.cos(b), math.sin(a) * math.sin(b)]); c = np.array([self.g["hga_px"], 0, self.g["hga_pz"]]) + self.g["hga_arm"] * n
        A = IV.attitude if self.model == "free" else IV.attitude_full; out = []
        for k, m in enumerate(self.N, 1):
            R = A(p, k, m.ts, 4.0); L = [IV.lookup(R, m.S, m.O, self.tab[j][k - 1], m.nsub) for j in (i, i + 1)]
            out.append(np.hstack([(1 - f) * L[0] + f * L[1], IV.antenna(R, m.S, m.O, n, c, self.g["hga_r"], *self.occ[4:], m.nsub)]))
        return np.vstack(out)

    def prior(self, v):
        """Gaussian prior terms, or None outside the limits.  Moments must obey the triangle rule on both kinds of rotation."""
        p = dict(zip(self.names, v))
        if not (abs(p["dec"]) < 90 and self.nodes[0] < p["delta"] < self.nodes[-1] and -20 < p["ant_th"] < 200): return None
        if self.model == "free":
            i1 = p["i1"]; r = i1 / p["ratio"] ** 2 / (1 - i1); i2 = 1 / (1 + r) if r > -.999 else 9.
            ok = (.45 < i1 < .995 and .45 < i2 < .995 and i1 + i2 > 1) if i1 < 1 else (1.005 < i1 < 2.2 and 1.005 < i2 < 2.2 and 1 + min(i1, i2) > max(i1, i2)); return [] if ok and 6 < p["ratio"] < 7.4 and 0 <= p["amp"] < .3 else None
        d = np.array([p["i1"], p["i2"]]) - MASS[0]; return [*(np.linalg.cholesky(MASS[1]).T @ d), p["tilt"] / 8] if .45 < p["i1"] < .995 and .45 < p["i2"] < .995 else None

    def residual(self, v):
        """Whitened residuals and prior terms at the best reflectances (for the optimiser)."""
        C, x, _ = self.optimum(v); q = self.prior(v); out = [self.wy[k] - self.W[k] @ (C[s] @ x) for k, s in enumerate(self.sl)] + [((x - self.c) * np.sqrt(self.w))[self.free]]; return np.concatenate(out + [np.zeros(3) if q is None and self.model == "mass" else (q or [])])

    def logp(self, w):
        v, ls = w[:-2], w[-2:]; q = self.prior(v)
        if q is None or np.any(ls < -.7) or np.any(ls > 1.2): return -np.inf
        _, H, g, y2 = self.normal(v, ls); f = self.free; Hf = H[np.ix_(f, f)]; Lh = np.linalg.cholesky(Hf); m = np.linalg.solve(Lh.T, np.linalg.solve(Lh, g[f])); S = np.linalg.inv(Hf); L = np.linalg.cholesky((S + S.T) / 2)
        return -.5 * (y2 - float(g[f] @ m)) - self.n1 * ls[0] - (len(self.y) - self.n1) * ls[1] - np.log(np.diag(Lh)).sum() + .5 * np.log(self.w[f]).sum() + ln_box(L, m, self.lo[f], self.hi[f], self.U) - .5 * sum(a * a for a in q)


def kernel(t, a, lr, lw, P, Pw):
    """Model error in units of the measurement error: amplitude a, correlation lengths lr, lw in turn and wobble phase."""
    d = t[:, None] - t[None, :]; return a * a * np.exp(-2 * (np.sin(math.pi * d / P) / lr) ** 2 - 2 * (np.sin(math.pi * d / Pw) / lw) ** 2)


@njit(cache=True)
def gibbs(H, g, lo, hi, x, sweeps, seed):
    """Draw from the Gaussian with precision H and H mean = g, truncated to [lo, hi] (rejection within each coordinate)."""
    np.random.seed(seed); n = len(x)
    for _ in range(sweeps):
        for a in range(n):
            if hi[a] <= lo[a]: x[a] = lo[a]; continue
            m = (g[a] - (H[a] * x).sum() + H[a, a] * x[a]) / H[a, a]; s = 1 / math.sqrt(H[a, a]); ok = False
            for _ in range(60):
                z = m + s * np.random.normal()
                if lo[a] <= z <= hi[a]: x[a] = z; ok = True; break
            if not ok:             # far tail: uniform proposal with Metropolis step
                z = lo[a] + (hi[a] - lo[a]) * np.random.random()
                if math.log(np.random.random() + 1e-300) < (-.5 * ((z - m) / s) ** 2 + .5 * ((x[a] - m) / s) ** 2): x[a] = z
    return x


def draw(P, w, seed, sweeps=4000):
    """One draw of the reflectances given attitude and error scales, started from the optimum."""
    _, H, g, _ = P.normal(w[:-2], w[-2:]); x = IV.exact_solve(H, g, P.lo, P.hi, np.clip(P.c, P.lo, P.hi)); return gibbs(H, g, P.lo, P.hi, x, sweeps, seed).copy()


def jacobian(P, v, sc): return np.stack([(P.residual(v + h) - P.residual(v - h)) / (2 * h.max()) for h in np.diag(sc * .06)], 1)


def tie_nights(P, v, keep=4):
    """Starting points for the free model from a solution whose second night had its own wobble phase (slot `tau` holds chi_2):
    scan the time along the common path and the turn phase of night 2; returns the best few."""
    i = {k: j for j, k in enumerate(P.names)}; v = v.copy(); v[i["i1"]] = np.clip(v[i["i1"]], .47, .98) if v[i["i1"]] < 1 else np.clip(v[i["i1"]], 1.03, 1.9); c = []
    for tau in np.arange(0, 1430, 40.):
        for ph in np.arange(0, 360, 20.): w = v.copy(); w[i["tau"]] = tau; w[i["phi_2"]] = ph; c.append((float((P.residual(w) ** 2).sum()), w))
    return [w for _, w in sorted(c, key=lambda q: q[0])[:keep]]


def refine(P, v, nfev=12):
    """Least squares from v, kept inside the prior limits."""
    sc = np.array(STEP[P.model]); i = {k: j for j, k in enumerate(P.names)}; lo, hi = np.full(len(v), -np.inf), np.full(len(v), np.inf)
    lim = [("dec", -89.9, 89.9), ("ant_th", -19, 199), ("delta", P.nodes[0] + .1, P.nodes[-1] - .1)] + ([("amp", 0, .29), ("ratio", 6.02, 7.38), ("i1", .455, .985) if v[i["i1"]] < 1 else ("i1", 1.02, 1.95)] if P.model == "free" else [("i1", .455, .985), ("i2", .455, .985)])
    for k, a, b in lim: lo[i[k]], hi[i[k]] = a, b
    return least_squares(P.residual, np.clip(v, lo + 1e-6, hi - 1e-6), jac=lambda v: jacobian(P, v, sc), x_scale=sc, bounds=(lo, hi), max_nfev=nfev)


def main(mode, seconds, ens=0):
    T0 = time.time(); P = Problem(mode); rng = np.random.default_rng(100 * ens + 5); truth = None; s = refine(P, P.x0); sc = np.array(STEP[P.model])
    if mode == "synth":
        truth = s.x.copy(); C, xt, _ = P.optimum(truth); r2 = np.random.default_rng(77); nz = [np.linalg.solve(P.W[k], r2.normal(size=len(n.t))) for k, n in enumerate(P.N)]; P.y = C @ xt + np.concatenate(nz)
        for k, q in enumerate(P.sl): P.N[k].y = P.y[q]; P.wy[k] = P.W[k] @ P.y[q]
        s = refine(P, truth + rng.normal(size=len(sc)) * sc * .1); np.save("data/synth_reflectance.npy", xt)
    H = s.jac.T @ s.jac + np.diag(1 / (sc * 2) ** 2); cov = np.linalg.inv(H); nd = len(sc) + 2; nw = 3 * nd + 3; nw += nw % 2; w0 = []; shrink = 1.0
    while len(w0) < nw:
        shrink = max(shrink * .995, .05); w = np.concatenate([s.x + shrink * (rng.multivariate_normal(s.x, cov) - s.x), rng.normal(size=2) * .04])
        if np.isfinite(P.logp(w)): w0.append(w)
    print(f"{mode}{ens}: start objective {2 * s.cost:.1f} after {time.time() - T0:.0f}s", flush=True); S = emcee.EnsembleSampler(nw, nd, P.logp, moves=[(emcee.moves.DEMove(gamma0=1.1 / math.sqrt(2 * nd)), .55), (emcee.moves.DEMove(), .15), (emcee.moves.DESnookerMove(), .1), (emcee.moves.StretchMove(), .2)]); st = np.array(w0); last = time.time()
    while True:
        st = S.run_mcmc(st, 20, skip_initial_state_check=True); n = S.iteration; end = time.time() - T0 > seconds
        if end or time.time() - last > 60:
            last = time.time(); ch, lp = S.get_chain(), S.get_log_prob(); print(f"{mode}{ens}: {n} steps, acceptance {S.acceptance_fraction.mean():.2f}, best logp {lp.max():.1f}, {last - T0:.0f}s", flush=True)
            t = f"data/posterior_{mode}_{ens}.tmp.npz"; np.savez(t, chain=ch[::4].astype(np.float64), logp=lp[::4], names=P.names + ["ln_s1", "ln_s2"], best=ch.reshape(-1, nd)[lp.argmax()], truth=truth if truth is not None else np.zeros(0), steps=n, model=P.model); os.replace(t, f"data/posterior_{mode}_{ens}.npz")
        if end: return


if __name__ == "__main__": main(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 0)
