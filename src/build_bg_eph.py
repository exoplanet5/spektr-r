"""Hourly J2000 geocentric ephemeris from Bill Gray's TLE archive: Spektr-R (2011-037A), 2011-07 -> 2026-01-01, and
IBEX (2008-051A, the stable 3:1 comparison object), 2018 -> 2026 with a gap in 2020.

  src/build_bg_eph.py            -> data/bg_eph_1h.npy
  src/build_bg_eph.py 08051a     -> data/ibex_eph_1h.npy

Files and date ranges follow ~/tles/tle_list.txt (read only).  Each TLE is evaluated exactly like sat_code/get_vect
(bgtle.py, from the Chang'e 3 study).  Writes data/bg_eph_1h.npy: jd_tt, x, y, z, vx, vy, vz, worst_resid_km.
"""
import re, time
import numpy as np
from astropy.time import Time
import bgtle

LIST = "/Users/mickey/tles/tle_list.txt"


def ranges(prefix="11037a"):
    out, rng = [], None
    lines = open(LIST).read().splitlines()
    for i, ln in enumerate(lines):
        if ln.startswith("# Range:"):
            rng = ln.split()[2:4]
        m = re.match(r"# Include (%s\w*\.tle)" % prefix, ln)
        if m and rng:
            out.append((m.group(1), Time(rng[0]).mjd, Time(rng[1]).mjd))
    return out


if __name__ == "__main__":
    import sys
    prefix = sys.argv[1] if len(sys.argv) > 1 else "11037a"
    outfile = {"11037a": "data/bg_eph_1h.npy", "08051a": "data/ibex_eph_1h.npy"}[prefix]
    parts = []
    for f, m0, m1 in ranges(prefix):
        t0 = time.time()
        e = bgtle.dense_ephemeris("/Users/mickey/tles/" + f, 1 / 24.0)
        k = (e[:, 0] >= m0 + 2400000.5 - 1e-6) & (e[:, 0] < m1 + 2400000.5 - 1e-6)
        print(f, len(e), "->", k.sum(), f"{time.time()-t0:.1f}s", "median worst resid", np.nanmedian(e[:, 7]), flush=True)
        parts.append(e[k])
    eph = np.vstack(parts)
    _, idx = np.unique(np.round(eph[:, 0], 6), return_index=True)
    eph = eph[idx]
    np.save(outfile, eph)
    print(eph.shape, Time(eph[0, 0], format="jd").iso, Time(eph[-1, 0], format="jd").iso, np.isnan(eph).any(axis=1).sum(), "nan rows")
    d = np.diff(eph[:, 0]) * 24
    print("gaps > 1 h:", [(Time(eph[i, 0], format="jd").iso[:10], round(d[i], 1)) for i in np.where(d > 1.01)[0]])
