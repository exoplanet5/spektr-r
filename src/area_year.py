"""Area shown to the Sun through the year for the attitude solutions, if the angular momentum kept its direction.

The orbit fits give the radiation-pressure coefficient now (Nov-Dec 2026, AMR 0.01686) and its average over 2026
(0.0146-0.0151 from the linked fit).  For each attitude solution this computes the rotation-averaged area presented to
the Sun as the Sun moves round the sky, and the ratio of the 2026 mean to the December value.
Writes data/area_year.npz and prints a table.
"""
import math
import numpy as np
from astropy.time import Time
import dyn, tumble as TB, fit_tumble as FT


def mean_area(par, sun_dirs, P2, n=96):
    tt = np.linspace(0, P2, n, endpoint=False)
    R = FT.attitude(par, tt)[0]
    P, Nn, A, C, K = TB.build_body(round(float(par.get("delta", 0.0)), 1))
    out = np.zeros(len(sun_dirs))
    for j, s in enumerate(sun_dirs):
        acc = 0.0
        for k in range(n):
            sb = R[k].T @ s
            ci = Nn @ sb
            for i in np.where(ci > 0)[0]:
                if TB._visible(P[i], sb, K[i]):
                    acc += A[i] * ci[i]
        out[j] = acc / n
    return out


if __name__ == "__main__":
    import csv
    D, mask = FT._context()
    per = np.load("data/lc_periods.npz"); P2 = float(per["P2"])
    jd = Time("2026-01-01", scale="tt").jd + np.arange(0, 366, 10.0)
    sun = dyn.sun_geo(jd)[0].T; sun /= np.linalg.norm(sun, axis=1)[:, None]
    s_dec = D["S"].mean(0); s_dec /= np.linalg.norm(s_dec)
    Zw = np.load("data/tumble_wobble.npz"); Zs = np.load("data/tumble_spin.npz")
    sols = [("wobble " + str(m), FT.wob_par(x, str(m)), c) for x, m, c in zip(Zw["x"], Zw["mode"], Zw["chi2"])][:5]
    sols += [("spin", FT.spin_par(x), c) for x, c in zip(Zs["x"][:7], Zs["chi2"][:7])]
    out = []
    print("solution        chi2    L (RA, Dec)     area Dec 19   2026 mean (min-max)   ratio mean/Dec   Nov 10-Dec 19 mean / Dec 19")
    for name, par, c in sols:
        a = mean_area(par, sun, P2)
        a0 = mean_area(par, [s_dec], P2)[0]
        nd = (jd >= Time("2026-11-10").jd) & (jd <= Time("2026-12-20").jd)
        print(f"{name:14s} {c:6.1f}  ({par['ra']:5.1f}, {par['dec']:+5.1f})   {a0:6.1f} m2    {a.mean():5.1f} ({a.min():4.1f}-{a.max():4.1f})      "
              f"{a.mean() / a0:.3f}            {a[nd].mean() / a0:.3f}", flush=True)
        out.append((par["ra"], par["dec"], c, a0, a.mean(), a.min(), a.max()))
    np.savez("data/area_year.npz", jd=jd, table=np.array(out))
    print("orbit fits: AMR Nov-Dec 0.01686; 2026 average 0.01465-0.01506  ->  ratio 0.87-0.89")
