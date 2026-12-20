"""Prediction ensemble of Spektr-R from the Nov-Dec 2026 orbit, with the compiled propagator (fastprop.py).

Members: the nominal fit, four fit variants, and N_MC orbits drawn from the fit covariance (scaled by sqrt(chi2/dof))
plus the scatter of the variants; each Monte-Carlo orbit gets its own cannonball AMR, scattered by SIG_AMR.
Every orbit runs to T_END or to re-entry (perigee below 120 km), lunar impact, or 3 million km from the Earth.

  src/predict.py run [years]     -> data/ensemble.npz   (one row per revolution and member)
  src/predict.py nominal         -> data/nominal_pred.npz (hourly states of the nominal, 12 years; precise-model check)

Per-revolution columns (float32, NaN padded): P (apogee to apogee, d), a, e, i_eq, I_moon, w_moon, theta (longitude of the
apogee minus the Moon's, in the Moon's orbit plane, at apogee), q_min, dmoon_min, raan, Q.  Times (JD TT) are float64.
"""
import sys, time
import numpy as np
from astropy.time import Time
import fastprop as FP, orbit_diag as OD, dyn

N_MC = 300
SIG_AMR = 0.10            # 1-sigma relative change of the radiation-pressure coefficient after Dec 2026 (see README)
ETA = 0.02
COLS = ["P", "a", "e", "i_eq", "I_moon", "w_moon", "theta", "q_min", "dmoon_min", "raan", "Q"]
_TABS = {}


def members(verbose=True):
    rng = np.random.default_rng(20261219)
    F = np.load("data/fit_novdec.npz", allow_pickle=True)
    jd0 = float(F["jd0"]); P = F["p"]; names = [str(n) for n in F["names"]]
    keep = [0, 1, 2, 3, 4]                                  # nominal, A1A2A3, without P13, uniform 0.5", no timing sigma
    cov = F["cov"]
    nfree = int(F["nfree"][0])
    kf = max(1.0, float(np.sqrt(F["chi2"][0] / (F["nres"][0] - nfree))))
    d = P[keep[1:], :7] - P[0, :7]
    Cs = kf**2 * cov[:7, :7] + d.T @ d / len(d)
    S = rng.multivariate_normal(P[0, :7], Cs, N_MC)
    amr_nom = P[keep, 6] / FP.P_SRP
    amr_mc = S[:, 6] / FP.P_SRP * (1 + SIG_AMR * rng.standard_normal(N_MC))
    Y0 = np.vstack([P[keep, :6], S[:, :6]])
    AMR = np.concatenate([amr_nom, amr_mc])
    kind = np.array(["nominal"] + [names[k] for k in keep[1:]] + ["mc"] * N_MC)
    if verbose:
        print(f"covariance scale {kf:.2f}; variant rms at epoch: {np.sqrt((d[:, :3]**2).sum(1).mean()):.2f} km, "
              f"{1e6 * np.sqrt((d[:, 3:6]**2).sum(1).mean()):.2f} mm/s; MC 1-sigma: "
              f"{np.sqrt(np.trace(Cs[:3, :3])):.2f} km, {1e6 * np.sqrt(np.trace(Cs[3:6, 3:6])):.2f} mm/s; AMR {amr_nom[0]:.5f} x (1 +- {SIG_AMR})")
    return jd0, Y0, AMR, kind


def per_rev(apo):
    """Derived per-revolution quantities from the apogee records of fastprop.run."""
    jd = apo[:, 0]; y = apo[:, 1:7]
    el = OD.elements_moonplane(jd, y)
    P = np.full(len(jd), np.nan); P[1:] = np.diff(jd)
    out = np.column_stack([P, el["a"], el["e"], el["i"], el["I_moon"], el["w_moon"], el["apo_lon_rel_moon"], apo[:, 7], apo[:, 8],
                           el["raan"], el["Q"]])
    return jd, out.astype(np.float32)


def _one(job):
    k, jd0, y0, amr, jd1 = job
    key = (jd0, jd1)
    if key not in _TABS:
        _TABS[key] = FP.tables(jd0, jd1 + 5)
    r = FP.propagate(jd0, y0, jd1, amr, _TABS[key], eta=ETA)
    jd, tab = per_rev(r["apo"]) if len(r["apo"]) else (np.zeros(0), np.zeros((0, len(COLS)), np.float32))
    return k, jd, tab, r["event"], r["jd_event"]


def run_ensemble(jd0, Y0, AMR, jd1, procs=9):
    from multiprocessing import Pool
    jobs = [(k, jd0, Y0[k], float(AMR[k]), jd1) for k in range(len(Y0))]
    with Pool(procs) as pool:
        out = pool.map(_one, jobs, chunksize=4)
    out.sort(key=lambda o: o[0])
    nmax = max(len(o[1]) for o in out)
    JD = np.full((len(out), nmax), np.nan); TAB = np.full((len(out), nmax, len(COLS)), np.nan, np.float32)
    for k, jd, tab, ev, jev in out:
        JD[k, :len(jd)] = jd; TAB[k, :len(jd)] = tab
    return JD, TAB, np.array([o[3] for o in out]), np.array([o[4] for o in out])


if __name__ == "__main__":
    what = sys.argv[1]
    jd0, Y0, AMR, kind = members()
    if what == "run":
        years = float(sys.argv[2]) if len(sys.argv) > 2 else 100.0
        jd1 = jd0 + years * 365.25
        t = time.time()
        JD, TAB, ev, jev = run_ensemble(jd0, Y0, AMR, jd1)
        print(f"{len(Y0)} orbits x {years:.0f} yr in {time.time() - t:.0f} s")
        np.savez_compressed("data/ensemble.npz", jd0=jd0, jd1=jd1, jd=JD, tab=TAB, cols=COLS, event=ev, event_jd=jev, kind=kind, amr=AMR,
                            y0=Y0)
        for nm in np.unique(ev):
            m = ev == nm
            yrs = (jev[m] - jd0) / 365.25
            print(f"  {nm:14s} {m.sum():4d} of {len(ev)} ({100 * m.mean():.1f} %)" + ("" if nm == "none" else
                  f"   first {Time(jev[m].min(), format='jd').iso[:10]}, median after {np.median(yrs):.1f} yr"))
        print("nominal:", ev[0], Time(jev[0], format="jd").iso[:10])
    elif what == "nominal":
        import force
        yrs = 12.0
        jd1 = jd0 + yrs * 365.25
        tabs = FP.tables(jd0, jd1 + 5)
        r = FP.propagate(jd0, Y0[0], jd1, AMR[0], tabs, eta=ETA, out_step_d=1 / 24.0)     # same step as the ensemble: member 0
        # the precise Python model for the first 3 years, as a check of the compiled one
        jdc = jd0 + np.arange(0, 3 * 365.25 + 1e-9, 1.0)
        t = time.time()
        yc = force.propagate(jd0, Y0[0], jdc, AMR[0] * FP.P_SRP, nmax=4)
        k = np.searchsorted(r["out"][:, 0], jdc)
        d = np.linalg.norm(r["out"][np.clip(k, 0, len(r["out"]) - 1), 1:4] - yc[:, :3], axis=1)
        print(f"compiled - precise model (nominal): {d[30]:.1f} km at 30 d, {d[180]:.0f} at 180 d, {d[365]:.0f} at 1 yr, "
              f"{d[730]:.0f} at 2 yr, {d[-1]:.0f} at 3 yr   ({time.time() - t:.0f} s)")
        np.savez_compressed("data/nominal_pred.npz", jd=r["out"][:, 0], y=r["out"][:, 1:7], apo=r["apo"], event=r["event"],
                            jd_event=r["jd_event"], jd_check=jdc, y_check=yc, d_check=d, amr=AMR[0])
