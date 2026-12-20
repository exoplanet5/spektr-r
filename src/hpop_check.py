"""Cross-check of the two force-model codes of this project against HPOP (commit 3a16d07 or later: GGM03C Earth field
and planets on by default) from the nominal state of the Nov-Dec fit.  Writes data/hpop_check.log via the shell."""
import os, sys, time, subprocess
import numpy as np
from astropy.time import Time
sys.path.append(os.path.expanduser("~/ciscluar/hpop"))
import hpop_api as hpop
import fastprop as FP

if __name__ == "__main__":
    N = np.load("data/fit_novdec.npz"); jd0 = float(N["jd0"]); p = N["p"][0]; amr = p[6] / FP.P_SRP
    C = np.load("data/nominal_pred.npz")
    jd = C["jd_check"]; yf = C["y_check"]                      # force.py, daily, 3 yr
    days = (30, 180, 365, 730, 1095)
    print("HPOP commit", subprocess.run(["git", "-C", os.path.expanduser("~/ciscluar/hpop"), "rev-parse", "--short", "HEAD"],
                                         capture_output=True, text=True).stdout.strip(), "ephemeris", hpop.EPHEMERIS_NAME)
    tabs = FP.tables(jd0, jd[-1] + 5)
    yc = FP.propagate(jd0, p[:6], jd[-1], amr, tabs, eta=0.01, out_step_d=1.0)["out"][:, 1:7]
    fmt = lambda d: " / ".join(f"{d[k]:.1f}" for k in days if k < len(d))
    for name, kw in (("default (Earth 8x8, planets)", {}), ("earth_degree=4", dict(earth_degree=4)), ("earth_degree=12", dict(earth_degree=12)),
                     ("point-mass Earth, no planets", dict(earth_harmonics=False, planets=False))):
        t = time.time()
        tr = hpop.propagate(p[:6], jd0, end=float(jd[-1] - jd0), scale="tt", srp=True, amr=amr, cr=1.0, **kw)
        yh = tr.states(Time(jd, format="jd", scale="tt"))
        n = min(len(yh), len(yc))
        print(f"HPOP {name:30s} ({time.time() - t:4.1f} s)  |HPOP - force.py| km at 30/180/365/730/1095 d: {fmt(np.linalg.norm(yh[:, :3] - yf[:, :3], axis=1))}"
              f"   |HPOP - fastprop|: {fmt(np.linalg.norm(yh[:n, :3] - yc[:n, :3], axis=1))}", flush=True)
        if not kw:
            print("     force keywords:", tr.force)
    print(f"|fastprop - force.py|: {fmt(np.linalg.norm(yc[:len(yf), :3] - yf[:len(yc), :3], axis=1))}")
