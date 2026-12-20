"""Spin / tumbling state of Spektr-R from the 2026-12-19 P13 light curve (480 x 20 s, RASA 11 + QHY268M, Lum).

Stages (run from the project folder):
  src/fit_tumble.py periods     two periods and the flash list            -> data/lc_periods.npz, data/lc_flashes.csv
  src/fit_tumble.py spin [n]    principal-axis rotation, global search    -> data/tumble_spin.npz
  src/fit_tumble.py wobble [n]  free precession (two periods), from spin  -> data/tumble_wobble.npz

Model: tumble.py.  Nonlinear parameters are searched with differential evolution; the albedos of the five
components are solved by non-negative least squares inside every trial.
"""
import sys, math, time
import numpy as np
from scipy.optimize import nnls, lsq_linear, differential_evolution, least_squares
import tumble as TB

# upper limits of the Lambert albedos: dish front (carbon fibre), dish back (insulation blankets), bus + focal container,
# solar cells, back of the wings.
ALB_MAX = np.array([0.6, 0.7, 0.7, 0.25, 0.6])
import os
if os.environ.get("TUMBLE_FRONT_MAX"):                  # test: a dark dish front, so that the back must make the main maximum
    ALB_MAX[0] = float(os.environ["TUMBLE_FRONT_MAX"])
T0 = 15.0                     # the model clock starts 15 s before the first mid-exposure
P1_0, P2_0 = 107.8038, 718.0


# ---------------------------------------------------------------- periods and flashes
def fourier_design(t, P1, K, P2=None, J=0):
    cols = [np.ones_like(t)]
    for k in range(0, K + 1):
        for j in (range(-J, J + 1) if P2 else [0]):
            if k == 0 and j <= 0:
                continue
            f = k / P1 + (j / P2 if P2 else 0.0)
            att = np.sinc(f * TB.T_EXP); w = 2 * np.pi * f
            cols += [att * np.cos(w * t), att * np.sin(w * t)]
    return np.column_stack(cols)


def fourier_fit(t, y, e, P1, K, P2=None, J=0):
    A = fourier_design(t, P1, K, P2, J)
    c = np.linalg.lstsq(A / e[:, None], y / e, rcond=None)[0]
    r = (y - A @ c) / e
    return float(r @ r), c, A.shape[1]


def smooth_mask(D, K=6, hi=4.0, lo=-6.0):
    """Points on the smooth (diffuse) light curve: iterative clipping of the flashes against a one-period Fourier series."""
    t, F, e = D["t"], D["flux"], D["err"]
    m = D["good"].copy()
    for _ in range(8):
        _, c, _ = fourier_fit(t[m], F[m], e[m], P1_0, K)
        r = (F - fourier_design(t, P1_0, K) @ c) / e
        new = D["good"] & (r < hi) & (r > lo)
        if np.array_equal(new, m):
            break
        m = new
    return m, r, F - fourier_design(t, P1_0, K) @ c


# ---------------------------------------------------------------- attitude model
def attitude(par, ts):
    """par: dict with ra, dec (angular momentum, ICRF deg), th3, ph3 (principal axis 3 in the body frame: angle from +X,
    azimuth about X from +Y, deg), kap (rotation of axes 1, 2 about 3, deg), i1, i2 (I1/I3, I2/I3), P (s, 2 pi / w3),
    amp, chi (transverse angular velocity / w3 and its phase, deg), phi0 (deg).  Returns R body -> inertial (T,3,3)."""
    e3 = np.array([math.cos(math.radians(par["th3"])), math.sin(math.radians(par["th3"])) * math.cos(math.radians(par["ph3"])),
                   math.sin(math.radians(par["th3"])) * math.sin(math.radians(par["ph3"]))])
    B = TB.frame_from_axis(e3, ref=np.array([1.0, 0.0, 0.0]))
    k = math.radians(par.get("kap", 0.0)); ck, sk = math.cos(k), math.sin(k)
    B = B @ np.array([[ck, -sk, 0], [sk, ck, 0], [0, 0, 1.0]])          # columns: principal axes in body coordinates
    I = np.array([par.get("i1", 1.0), par.get("i2", 1.0), 1.0])
    w3 = 2 * math.pi / par["P"]
    a = par.get("amp", 0.0); chi = math.radians(par.get("chi", 0.0))
    w0 = np.array([w3 * a * math.cos(chi), w3 * a * math.sin(chi), w3])
    Lp = I * w0; Lp = Lp / np.linalg.norm(Lp)
    Lin = TB.unit(par["ra"], par["dec"])
    f0 = math.radians(par["phi0"]); c0, s0 = math.cos(f0), math.sin(f0)
    Q0 = TB.frame_from_axis(Lin) @ np.array([[c0, -s0, 0], [s0, c0, 0], [0, 0, 1.0]]) @ TB.frame_from_axis(Lp).T
    Rp = TB.rotate(TB.quat_from_matrix(Q0), w0, I, ts + T0, 0.25)       # principal -> inertial
    return Rp @ B.T, B, w0, I


class Model:
    def __init__(self, D, mask, delta=0.0):
        self.D = D; self.mask = mask
        self.idx = np.where(mask)[0]
        ns = D["nsub"]
        sel = (self.idx[:, None] * ns + np.arange(ns)[None, :]).ravel()
        self.ts = D["ts"][sel]; self.S = D["Ss"][sel]; self.O = D["Os"][sel]
        self.y = D["flux"][mask]; self.e = D["err"][mask]
        self.bodies = {}
        self.delta = None
        self.set_delta(delta)

    def set_delta(self, delta):
        key = round(float(delta), 1)
        if key not in self.bodies:
            self.bodies[key] = TB.build_body(key)
        self.body = self.bodies[key]; self.delta = key

    def basis(self, par):
        self.set_delta(par.get("delta", 0.0))
        R = attitude(par, self.ts)[0]
        C = TB.components(R, self.S, self.O, *self.body)
        return C.reshape(len(self.idx), self.D["nsub"], TB.NCOMP).mean(1)

    def solve(self, par, floor=0.0):
        """Albedos (0..1) by bounded linear least squares.  Returns chi2, albedos, model flux."""
        Bm = self.basis(par)
        A = Bm / self.e[:, None]
        x, _ = nnls(A, self.y / self.e)
        if np.any(x > ALB_MAX):                            # physical albedos only
            x = lsq_linear(A, self.y / self.e, bounds=(0.0, ALB_MAX), method="bvls").x
        m = Bm @ x
        r = (self.y - m) / self.e
        return float(r @ r), x, m

    def full_curve(self, par, albedo, t, S, O, nsub=1):
        """Model flux at arbitrary instants (no exposure smearing when nsub = 1)."""
        self.set_delta(par.get("delta", 0.0))
        R = attitude(par, t)[0]
        return TB.components(R, S, O, *self.body) @ albedo, R


SPIN_KEYS = ["ra", "dec", "th3", "ph3", "phi0", "delta"]
SPIN_BOUNDS = [(0, 360), (-90, 90), (0, 180), (0, 180), (0, 360), (-90, 90)]


def spin_par(x, P=P1_0):
    p = dict(zip(SPIN_KEYS, x)); p["P"] = P
    return p


def _spin_cost(x, M, P):
    return M.solve(spin_par(x, P))[0]


_CTX = {}


def _context():
    if not _CTX:
        D = TB.load_photometry()
        _CTX["D"] = D; _CTX["mask"] = smooth_mask(D)[0]
    return _CTX["D"], _CTX["mask"]


def _run_spin(seed):
    D, mask = _context()
    M = Model(D, mask)
    r = differential_evolution(_spin_cost, SPIN_BOUNDS, args=(M, P1_0), seed=seed, popsize=20, maxiter=140, tol=1e-6,
                               mutation=(0.4, 1.0), recombination=0.8, polish=False, init="sobol")
    return r.x, r.fun


WOB_KEYS = ["ra", "dec", "th3", "ph3", "kap", "phi0", "delta", "P", "i1", "P2", "amp", "chi"]


def wob_par(x, mode="sam"):
    """Axis 3 is the axis the body turns about.  sam: it has the largest moment (i1, i2 < 1); lam: the smallest (> 1).
    i2 follows from i1 and the small-amplitude wobble period P2: (1-i1)(1-i2)/(i1 i2) = (P/P2)^2."""
    p = dict(zip(WOB_KEYS, x))
    rho2 = (p["P"] / p["P2"]) ** 2
    if mode == "sam":
        c = rho2 * p["i1"] / (1 - p["i1"]); p["i2"] = 1 / (1 + c)
    else:
        c = rho2 * p["i1"] / (p["i1"] - 1); p["i2"] = 1 / (1 - c) if c < 0.999 else 1e3
    return p


def _wob_cost(x, M, mode):
    return M.solve(wob_par(x, mode))[0]


def wob_bounds(x0, mode):
    ra, dec, th3, ph3, phi0, delta = x0
    b = [(ra - 40, ra + 40), (max(-90, dec - 30), min(90, dec + 30)), (max(0, th3 - 25), min(180, th3 + 25)), (ph3 - 40, ph3 + 40),
         (0, 180), (phi0 - 40, phi0 + 40), (max(-90, delta - 30), min(90, delta + 30)), (P1_0 - 0.08, P1_0 + 0.08),
         (0.45, 0.995) if mode == "sam" else (1.005, 2.2), (712.0, 725.0), (0.0, 0.3), (0, 360)]
    return b


def _run_wobble(job):
    k, x0, mode, seed = job
    D, mask = _context()
    M = Model(D, mask)
    r = differential_evolution(_wob_cost, wob_bounds(x0, mode), args=(M, mode), seed=seed, popsize=10, maxiter=150, tol=1e-7,
                               mutation=(0.4, 1.0), recombination=0.8, polish=False, init="sobol")
    return k, mode, r.x, r.fun


# physical variant: principal axes = geometric axes, the body turns about Z (largest moment in the mass budget of
# src/inertia_estimate.py), I1 = Ix, I2 = Iy.  Free: pole, phase, wing angle, P, Ix/Iz, P2, wobble amplitude and phase.
PHYS_KEYS = ["ra", "dec", "phi0", "delta", "P", "i1", "P2", "amp", "chi"]
PHYS_BOUNDS = [(0, 360), (-90, 90), (0, 360), (-90, 90), (P1_0 - 0.08, P1_0 + 0.08), (0.55, 0.95), (712.0, 725.0), (0.0, 0.5), (0, 360)]


def phys_par(x):
    p = dict(zip(PHYS_KEYS, x))
    p.update(th3=90.0, ph3=90.0, kap=0.0)              # axis 3 = +Z; axis 1 = +X, axis 2 = +Y (frame_from_axis with ref X)
    c = (p["P"] / p["P2"]) ** 2 * p["i1"] / (1 - p["i1"]); p["i2"] = 1 / (1 + c)
    return p


def _phys_cost(x, M):
    return M.solve(phys_par(x))[0]


def _run_phys(seed):
    D, mask = _context()
    M = Model(D, mask)
    r = differential_evolution(_phys_cost, PHYS_BOUNDS, args=(M,), seed=seed, popsize=14, maxiter=200, tol=1e-7,
                               mutation=(0.4, 1.0), recombination=0.8, polish=False, init="sobol")
    return r.x, r.fun


# ---------------------------------------------------------------- flashes against the attitude
def bisector_paths(par, D, idx, nsub=41):
    """Phase-angle bisector in the body frame during each exposure: (len(idx), nsub, 3)."""
    sub = (np.arange(nsub) - (nsub - 1) / 2) * TB.T_EXP / (nsub - 1)
    ts = (D["t"][idx][:, None] + sub[None, :]).ravel()
    H = D["S"][idx] + D["O"][idx]; H /= np.linalg.norm(H, axis=1)[:, None]
    R = attitude(par, ts)[0].reshape(len(idx), nsub, 3, 3)
    return np.einsum("tsji,tj->tsi", R, H)


def flash_normal(paths_f, paths_n, r0_deg=1.5):
    """Body-frame direction that the bisector crosses (within r0) in the most flash exposures and the fewest quiet ones.
    Returns (normal, hits among flashes, hits among quiet exposures, hit mask of the flashes)."""
    c0 = math.cos(math.radians(r0_deg))
    cand = paths_f.reshape(-1, 3)
    hf = (np.einsum("ci,tsi->cts", cand, paths_f) > c0).any(2)           # (cand, flashes)
    hn = (np.einsum("ci,tsi->cts", cand, paths_n) > c0).any(2)
    score = hf.sum(1) - hn.sum(1)
    k = int(np.argmax(score))
    return cand[k], int(hf[k].sum()), int(hn[k].sum()), hf[k]


def flash_groups(D, per):
    """Flash exposures by rotation phase: A (0.985), B (0.755), C (0.49), each +-0.1."""
    t = D["t"]; P1 = float(per["P1"])
    ph = (t / P1) % 1
    fl = np.zeros(len(t), bool); fl[per["flashes"]] = True
    quiet = np.zeros(len(t), bool); quiet[per["mask"]] = True
    out = {}
    for nm, c in (("A", 0.985), ("B", 0.755), ("C", 0.49)):
        near = np.abs((ph - c + 0.5) % 1 - 0.5) < 0.1
        out[nm] = (np.where(fl & near)[0], np.where(quiet & near)[0])
    return out


if __name__ == "__main__":
    what = sys.argv[1]
    D = TB.load_photometry()
    mask, rs, rflux = smooth_mask(D)
    if what == "periods":
        import csv
        t, F, e = D["t"], D["flux"], D["err"]
        m = mask
        Ps = P1_0 * (1 + np.linspace(-1e-3, 1e-3, 801))
        c2 = np.array([fourier_fit(t[m], F[m], e[m], P, 6)[0] for P in Ps])
        P1 = Ps[c2.argmin()]; red = c2.min() / (m.sum() - 13)
        P1e = np.ptp(Ps[c2 < c2.min() + red]) / 2
        P2s = np.linspace(560, 900, 681)
        c2w = np.array([fourier_fit(t[m], F[m], e[m], P1, 4, P2, 1)[0] for P2 in P2s])
        P2 = P2s[c2w.argmin()]
        c1 = fourier_fit(t[m], F[m], e[m], P1, 4)
        n2 = fourier_fit(t[m], F[m], e[m], P1, 4, P2, 1)[2]
        red2 = c2w.min() / (m.sum() - n2)
        P2e = np.ptp(P2s[c2w < c2w.min() + red2]) / 2
        print(f"good points {D['good'].sum()}, on the smooth curve {m.sum()}, flashes {(D['good'] & ~m & (rs > 0)).sum()}")
        print(f"P1 = {P1:.4f} +/- {P1e:.4f} s   (one-period Fourier series, order 6: chi2 {c2.min():.0f} for {m.sum() - 13})")
        print(f"P2 = {P2:.1f} +/- {P2e:.1f} s   (sidebands k/P1 +- 1/P2: chi2 {c1[0]:.0f} -> {c2w.min():.0f}, {n2 - c1[2]} more terms)")
        fl = np.where(D["good"] & ~m & (rs > 0))[0]
        with open("data/lc_flashes.csv", "w") as fp:
            w = csv.writer(fp)
            w.writerow(["index", "t_s", "rotation", "rot_phase", "wobble_phase", "excess_m2", "excess_sigma", "mag"])
            for i in fl:
                w.writerow([i, f"{t[i]:.1f}", f"{t[i] / P1:.3f}", f"{(t[i] / P1) % 1:.3f}", f"{(t[i] / P2) % 1:.3f}",
                            f"{rflux[i]:.2f}", f"{rs[i]:.1f}", f"{D['mag'][i]:.2f}"])
        np.savez("data/lc_periods.npz", P1=P1, P1e=P1e, P2=P2, P2e=P2e, Ps=Ps, c2=c2, P2s=P2s, c2w=c2w, mask=m, resid_sigma=rs,
                 resid_flux=rflux, flashes=fl)
    elif what == "spin":
        from multiprocessing import Pool
        nrun = int(sys.argv[2]) if len(sys.argv) > 2 else 8

        with Pool(min(nrun, 9)) as pool:
            res = pool.map(_run_spin, range(nrun), chunksize=1)
        res.sort(key=lambda r: r[1])
        M = Model(D, mask)
        for x, f in res:
            c2, alb, _ = M.solve(spin_par(x))
            print(f"chi2 {f:8.1f}  " + "  ".join(f"{k} {v:7.2f}" for k, v in zip(SPIN_KEYS, x)) + "  albedo " + np.array2string(alb, precision=3))
        out = "data/tumble_spin_darkfront.npz" if os.environ.get("TUMBLE_FRONT_MAX") else "data/tumble_spin.npz"
        np.savez(out, x=np.array([r[0] for r in res]), chi2=np.array([r[1] for r in res]), keys=SPIN_KEYS, nfit=mask.sum())
    elif what == "wobble":
        from multiprocessing import Pool
        Z = np.load("data/tumble_spin.npz")
        xs, c2 = Z["x"], Z["chi2"]
        # distinct spin solutions: different pole or body axis by more than 15 deg
        keep = []
        for k in np.argsort(c2):
            u = np.concatenate([TB.unit(xs[k, 0], xs[k, 1]), TB.unit(xs[k, 3], 90 - xs[k, 2])])
            if all(np.degrees(np.arccos(np.clip(u[:3] @ v[:3], -1, 1))) > 15 or np.degrees(np.arccos(np.clip(u[3:] @ v[3:], -1, 1))) > 15
                   for _, v in keep):
                keep.append((k, u))
            if len(keep) == 4:
                break
        jobs = [(k, xs[k], mode, 100 + i) for i, (k, _) in enumerate(keep) for mode in ("sam", "lam")]
        print("spin solutions used:", [(int(k), round(float(c2[k]), 1)) for k, _ in keep], flush=True)
        with Pool(min(len(jobs), 9)) as pool:
            res = pool.map(_run_wobble, jobs, chunksize=1)
        res.sort(key=lambda r: r[3])
        M = Model(D, mask)
        per = np.load("data/lc_periods.npz")
        G = flash_groups(D, per)
        for k, mode, x, f in res:
            p = wob_par(x, mode)
            _, alb, _ = M.solve(p)
            line = f"spin#{k} {mode} chi2 {f:7.1f} (spin {c2[k]:7.1f}) " + " ".join(f"{kk} {p[kk]:.3f}" for kk in WOB_KEYS + ["i2"])
            for nm, (fi, qi) in G.items():
                if len(fi) >= 3:
                    n, hf, hn, _ = flash_normal(bisector_paths(p, D, fi), bisector_paths(p, D, qi))
                    line += f" | {nm}: {hf}/{len(fi)} flashes, {hn}/{len(qi)} quiet"
            print(line + " | albedo " + np.array2string(alb, precision=3), flush=True)
        np.savez("data/tumble_wobble.npz", x=np.array([r[2] for r in res]), chi2=np.array([r[3] for r in res]),
                 mode=np.array([r[1] for r in res]), spin=np.array([r[0] for r in res]), keys=WOB_KEYS, nfit=mask.sum())
    elif what == "physical":
        from multiprocessing import Pool
        nrun = int(sys.argv[2]) if len(sys.argv) > 2 else 9
        with Pool(min(nrun, 9)) as pool:
            res = pool.map(_run_phys, range(200, 200 + nrun), chunksize=1)
        res.sort(key=lambda r: r[1])
        M = Model(D, mask)
        per = np.load("data/lc_periods.npz")
        G = flash_groups(D, per)
        for x, f in res:
            p = phys_par(x)
            _, alb, _ = M.solve(p)
            line = f"chi2 {f:7.1f} " + " ".join(f"{kk} {p[kk]:.3f}" for kk in PHYS_KEYS + ["i2"])
            for nm, (fi, qi) in G.items():
                if len(fi) >= 3:
                    n, hf, hn, _ = flash_normal(bisector_paths(p, D, fi), bisector_paths(p, D, qi))
                    line += f" | {nm}: {hf}/{len(fi)} flashes, {hn}/{len(qi)} quiet"
            print(line + " | albedo " + np.array2string(alb, precision=3), flush=True)
        np.savez("data/tumble_physical.npz", x=np.array([r[0] for r in res]), chi2=np.array([r[1] for r in res]), keys=PHYS_KEYS,
                 nfit=mask.sum())
