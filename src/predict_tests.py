"""Robustness of the ensemble outcome shares: integrator step, the source of the spread, and the force model.

  step        the same 305 orbits with half the step (eta 0.01)
  state only  Monte-Carlo states, every orbit with the nominal AMR
  AMR only    the nominal state, AMR scattered by 10 %
  AMR 3 %     as the main run with a 3 % AMR scatter
  J2 only     the main ensemble without tesserals, planets, shadow (mode 2)
  no J2       ... with a point-mass Earth (mode 0), as in HPOP
Writes data/predict_tests.npz (event, event_jd per case).  ~1 min per case.
"""
import time
import numpy as np
from multiprocessing import Pool
import predict as PR, fastprop as FP

YEARS = 100.0
_T = {}


def _one(job):
    k, jd0, y0, amr, jd1, eta, mode = job
    if (jd0, jd1) not in _T:
        _T[(jd0, jd1)] = FP.tables(jd0, jd1 + 5)
    r = FP.propagate(jd0, y0, jd1, amr, _T[(jd0, jd1)], eta=eta, mode=mode)
    q = r["apo"][:, 7] if len(r["apo"]) else np.array([np.nan])
    t = r["apo"][:, 0] if len(r["apo"]) else np.array([jd0])
    m29 = (t > jd0 + 730) & (t < jd0 + 1300)                 # 2028-12 .. 2030-07: the first deep perigee minimum
    return k, r["event"], r["jd_event"], float(np.nanmin(q[m29])) if m29.any() else np.nan


def case(name, Y0, AMR, jd0, eta=PR.ETA, mode=4):
    jd1 = jd0 + YEARS * 365.25
    t = time.time()
    with Pool(9) as pool:
        out = sorted(pool.map(_one, [(k, jd0, Y0[k], float(AMR[k]), jd1, eta, mode) for k in range(len(Y0))], chunksize=4))
    ev = np.array([o[1] for o in out]); jev = np.array([o[2] for o in out]); q29 = np.array([o[3] for o in out])
    yr = 2026.965 + (jev - jd0) / 365.25
    s = "  ".join(f"{nm} {100 * np.mean(ev == nm):4.1f}%" for nm in ("earth reentry", "escape", "moon impact", "none"))
    re = ev == "earth reentry"
    print(f"{name:12s} {s} | re-entry before 2030: {100 * np.mean(re & (yr < 2030)):4.1f}%, before 2035: {100 * np.mean(re & (yr < 2035)):4.1f}% | "
          f"lowest perigee 2029-30 (5/50/95 %): {np.nanpercentile(q29, 5):.0f} / {np.nanpercentile(q29, 50):.0f} / {np.nanpercentile(q29, 95):.0f} km"
          f"   [{time.time() - t:.0f} s]", flush=True)
    return ev, jev, q29


if __name__ == "__main__":
    jd0, Y0, AMR, kind = PR.members()
    rng = np.random.default_rng(7)
    n = len(Y0)
    res = {}
    res["main"] = case("main", Y0, AMR, jd0)
    res["step"] = case("step /2", Y0, AMR, jd0, eta=0.01)
    res["state"] = case("state only", Y0, np.full(n, AMR[0]), jd0)
    res["amr"] = case("AMR only", np.tile(Y0[0], (n, 1)), AMR[0] * (1 + 0.10 * rng.standard_normal(n)), jd0)
    res["amr3"] = case("AMR 3 %", Y0, AMR[0] + (AMR - AMR[0]) * 0.3, jd0)
    res["j2"] = case("J2 only", Y0, AMR, jd0, mode=2)
    res["noj2"] = case("no J2", Y0, AMR, jd0, mode=0)
    np.savez("data/predict_tests.npz", **{k + "_event": v[0] for k, v in res.items()}, **{k + "_jd": v[1] for k, v in res.items()},
             **{k + "_q29": v[2] for k, v in res.items()}, jd0=jd0)
