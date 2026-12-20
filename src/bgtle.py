"""Evaluate Bill Gray eph2tle TLE files exactly like sat_code/get_vect.

* ephemeris type 2 -> SGP4 even for deep-space periods (Bill's convention);
  type 0 -> SDP4 for P >= 225 min.
* t_since = (JD_TDT - (epoch_utc + dT/86400)) * 1440
* mean-of-date -> J2000 with IAU-1976 precession (as setup_precession()).
Each TLE is used only inside its "# MJD" validity window.
"""
import inspect
import numpy as np
import erfa
import sgp4.propagation as P
import sgp4.io as IO
from sgp4.earth_gravity import wgs72

_src = inspect.getsource(P.sgp4init).replace(
    "if 2*pi / satrec.no_unkozai >= 225.0:",
    "if 2*pi / satrec.no_unkozai >= 225.0 and not FORCE_SGP4:")
assert "FORCE_SGP4" in _src
P.FORCE_SGP4 = False
exec(compile(_src, P.__file__, "exec"), P.__dict__)
IO.sgp4init = P.sgp4init

# TT-UTC (s) for the leap-second eras spanned here
_LEAPS = [(41317.0, 42.184), (56109.0, 67.184), (57204.0, 68.184), (57754.0, 69.184)]


def tt_minus_utc(mjd_utc):
    out = 0.0
    for m, d in _LEAPS:
        if mjd_utc >= m:
            out = d
    return out


def read_tle_file(path):
    """Return list of (mjd_start_tdt, line1, line2, worst_resid_km) and ephem-range end."""
    recs, cur, end, wr = [], None, None, np.nan
    lines = open(path).read().splitlines()
    for i, ln in enumerate(lines):
        if ln.startswith("# Worst residual:"):
            wr = float(ln.split()[3])
        elif ln.startswith("# MJD "):
            cur = float(ln.split()[2])
        elif ln.startswith("# Ephem range:"):
            end = float(ln.split()[4])
        elif ln.startswith("1 ") and i + 1 < len(lines) and lines[i + 1].startswith("2 "):
            recs.append((cur, ln, lines[i + 1], wr))
    return recs, end


def _b36(field):
    """Signed 8-digit base-36 integer of Bill Gray's hex ('H') TLEs."""
    v = 0
    for ch in field[1:9]:
        v = v * 36 + int(ch, 36)
    return -v if field[0] == "-" else v


def _epoch_jd_utc(l1):
    yy = int(l1[18:20]); day = float(l1[20:32])
    year = 1900 + yy if yy >= 57 else 2000 + yy
    return erfa.cal2jd(year, 1, 1)[0] + erfa.cal2jd(year, 1, 1)[1] + day - 1.0


class BGTle:
    def __init__(self, l1, l2):
        etype = l1[62]
        self.hex = etype == "H"
        if self.hex:
            # state vector at epoch, mean equator & equinox of date (sat_code get_el.cpp / sdp4.cpp):
            # metres and 1e-4 m/s
            r = np.array([_b36(l1[33 + 10 * i: 42 + 10 * i]) for i in range(3)]) / 1e3
            v = np.array([_b36(l2[33 + 10 * i: 42 + 10 * i]) for i in range(3)]) * 1e-7
            self.epoch_utc = _epoch_jd_utc(l1)
            self.epoch_tdt = self.epoch_utc + tt_minus_utc(self.epoch_utc - 2400000.5) / 86400.0
            pm = erfa.pmat76(self.epoch_tdt, 0.0)
            self.epoch_state = np.concatenate([pm.T @ r, pm.T @ v])      # J2000, km, km/s
            return
        P.FORCE_SGP4 = (etype == "2")
        self.sat = IO.twoline2rv(l1, l2, wgs72)
        P.FORCE_SGP4 = False
        self.epoch_utc = self.sat.jdsatepoch + getattr(self.sat, "jdsatepochF", 0.0)
        self.epoch_tdt = self.epoch_utc + tt_minus_utc(self.epoch_utc - 2400000.5) / 86400.0

    def pos_j2000(self, jd_tdt):
        if self.hex:
            return self.state_j2000(jd_tdt)[:3]
        r, v = P.sgp4(self.sat, (jd_tdt - self.epoch_tdt) * 1440.0)
        if self.sat.error:
            return np.full(3, np.nan)
        return erfa.pmat76(jd_tdt, 0.0).T @ np.array(r)      # mean of date -> J2000

    def state_j2000(self, jd_tdt, fd=True, h=30.0):
        """km, km/s, J2000 mean equator (jd_tdt scalar).  With fd=True the velocity is the
        central difference (+-h s) of this TLE's own positions: SDP4's analytic velocity
        omits the derivative of the lunisolar periodics (~10 m/s errors in 2014-16 files)."""
        if self.hex:                   # numerical propagation (DE440 force model) from the epoch state
            import dyn
            if abs(jd_tdt - self.epoch_tdt) < 1e-9:
                return self.epoch_state.copy()
            return dyn.propagate(self.epoch_tdt, self.epoch_state, np.array([self.epoch_tdt, jd_tdt]), 0.0)[-1]
        r0 = self.pos_j2000(jd_tdt)
        if not fd:
            r, v = P.sgp4(self.sat, (jd_tdt - self.epoch_tdt) * 1440.0)
            return np.concatenate([r0, erfa.pmat76(jd_tdt, 0.0).T @ np.array(v)])
        dv = (self.pos_j2000(jd_tdt + h / 86400) - self.pos_j2000(jd_tdt - h / 86400)) / (2 * h)
        return np.concatenate([r0, dv])


def dense_ephemeris(path, step_days=1 / 24.0, amr=0.0):
    recs, end = read_tle_file(path)
    out = []
    for k, (m0, l1, l2, wr) in enumerate(recs):
        m1 = recs[k + 1][0] if k + 1 < len(recs) else end
        t = BGTle(l1, l2)
        if t.hex:                      # one integration per TLE over its validity window
            import dyn
            jd = np.arange(m0, m1 - 1e-9, step_days) + 2400000.5
            if abs(jd[0] - t.epoch_tdt) < 1e-6:
                grid = jd.copy(); grid[0] = t.epoch_tdt
            else:
                grid = np.concatenate([[t.epoch_tdt], jd])
            y = dyn.propagate(t.epoch_tdt, t.epoch_state, grid, amr)[-len(jd):]
            out.extend(np.column_stack([jd, y, np.full(len(jd), wr)]))
            continue
        for mjd in np.arange(m0, m1 - 1e-9, step_days):
            jd = mjd + 2400000.5
            out.append(np.concatenate([[jd], t.state_j2000(jd), [wr]]))
    return np.array(out)
