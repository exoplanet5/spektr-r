"""Tests of the linked 2026 fit: does a fuller Earth gravity field (EGM96 8x8 instead of 4x4) or a free A1 per half-year
remove the 6-8 arcsec strain?  Writes data/fit_linked_tests.log.  ~20 min per case."""
import sys, time
import numpy as np
import fit_orbit as FO, fitarc, obs

if __name__ == "__main__":
    O = FO.obs_linked()
    L = np.load("data/fit_linked.npz", allow_pickle=True)
    names = [str(n) for n in L["names"]]
    pa = L["p"][names.index("linked: state+A1")]
    jan = O["jd_utc"] < 2461100
    for nm, kw in (("A1, EGM96 8x8", dict(model=dict(nmax=8))), ("A1, no shadow", dict(model=dict(nmax=4, shadow=False)))):
        t = time.time()
        f = fitarc.fit("linked: " + nm, O, FO.JD0, pa, max_nfev=30, **kw)
        print(f"   rms Jan {np.sqrt(np.mean(f['dra'][jan]**2 + f['dde'][jan]**2)):.2f}\"  Nov-Dec "
              f"{np.sqrt(np.mean(f['dra'][~jan]**2 + f['dde'][~jan]**2)):.2f}\"  {time.time() - t:.0f} s", flush=True)
        np.save(f"data/fit_linked_test_{nm.split()[-1]}.npy", f["p"])
