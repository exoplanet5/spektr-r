"""MPC 80-column astrometry (and the RASA 11 photometry table) -> topocentric astrometric model and residuals.

Adapted from ~/ciscluar/Change3/src/obs80.py.  Observer positions come from the MPC parallax constants
(~/.find_orb/ObsCodes.htm, read only) or from a geodetic site in SITES, rotated to GCRS with astropy.
The model is the astrometric J2000 place: object at t - light-time, observer at t, in the barycentric frame,
i.e. the geocentric object is shifted by -(v_object + V_Earth) * tau.

Weights follow Find_Orb: a position sigma across the track and hypot(sigma, rate * time_sigma) along it.
"""
import glob, os
import numpy as np
from astropy.time import Time
from astropy.coordinates import EarthLocation
import astropy.units as u
import dyn

RE = 6378.137
C_KMS = 299792.458
OBSCODES = os.path.expanduser("~/.find_orb/ObsCodes.htm")
NEOCPSAT = os.path.expanduser("~/ciscluar/neocpsat/data")

# tracklets of Spektr-R in the neocpsat catalog (read only)
JAN = ["ST26A02", "A11x8BK", "A11x8BM", "A11x9z4", "CE288W2", "A11xpxR", "A11xtrp", "A11xtlq", "A11xtGV",
       "CE44PF2", "A11xxSR"]
NOVDEC = ["A11JwIW", "A11Jzqh", "A11K290", "C46UX71", "GS26066", "A11KdL1", "A11KdHV", "A11KeYH", "A11KCQj",
          "C46YFC1", "A11L2Ey", "A11LaYm"]

# geodetic sites without an MPC code: (lon E deg, lat deg, height m)
SITES = {}


def _codes():
    out = {}
    for ln in open(OBSCODES, errors="replace"):
        try:
            out[ln[:3]] = (float(ln[4:13]), float(ln[13:21]), float(ln[21:30]))
        except ValueError:
            pass
    return out


def site_location(code):
    if code in SITES:
        lon, lat, h = SITES[code]
        return EarthLocation.from_geodetic(lon * u.deg, lat * u.deg, h * u.m)
    lon, rc, rs = _codes()[code]
    lam = np.radians(lon)
    return EarthLocation.from_geocentric(rc * np.cos(lam) * RE * u.km, rc * np.sin(lam) * RE * u.km, rs * RE * u.km)


def parse80(paths):
    """Rows (jd_utc, ra, dec, code, mag, designation, line) from 80-column files; satellite and flagged lines skipped."""
    rows = []
    for p in paths:
        for ln in open(p):
            ln = ln.rstrip("\n")
            if len(ln) < 80 or ln[14] in "sSvVrRX" or ln[64] == "x":
                continue
            y, m, d = int(ln[15:19]), int(ln[20:22]), float(ln[23:32])
            ra = ln[32:44].split(); de = ln[44:56].split()
            ra_deg = 15 * (float(ra[0]) + float(ra[1]) / 60 + float(ra[2]) / 3600)
            sgn = -1 if de[0].startswith("-") else 1
            dec_deg = sgn * (abs(float(de[0])) + float(de[1]) / 60 + float(de[2]) / 3600)
            mag = float(ln[65:70]) if ln[65:70].strip() else np.nan
            jd = Time(f"{y}-{m:02d}-01", scale="utc").jd + (d - 1)
            rows.append((jd, ra_deg, dec_deg, ln[77:80], mag, ln[5:12].strip(), ln))
    return rows


def build(rows, sigma=0.5, time_sigma=1.0, sig_by_code=None):
    """rows: (jd_utc, ra, dec, code, mag, desig, line[, sigma]) -> observation dict with observer geometry and weights."""
    rows = sorted(rows, key=lambda r: r[0])
    jd_utc = np.array([r[0] for r in rows])
    t = Time(jd_utc, format="jd", scale="utc")
    code = np.array([r[3] for r in rows])
    pos = np.empty((len(rows), 3))
    for c in np.unique(code):
        k = code == c
        p, _ = site_location(c).get_gcrs_posvel(t[k])
        pos[k] = p.xyz.to_value(u.km).T
    p1, v1 = dyn._ssb_emb.compute_and_differentiate(t.tt.jd)
    p2, v2 = dyn._emb_earth.compute_and_differentiate(t.tt.jd)
    O = dict(earth_vel=((v1 + v2) / 86400.0).T, jd_tt=t.tt.jd, jd_utc=jd_utc, ra=np.array([r[1] for r in rows]),
             dec=np.array([r[2] for r in rows]), code=code, mag=np.array([r[4] for r in rows]), obs_pos=pos,
             desig=np.array([r[5] for r in rows]), line=[r[6] for r in rows])
    sig = np.array([r[7] if len(r) > 7 else (sig_by_code or {}).get(r[3], sigma) for r in rows], float)
    n = len(rows); uu = np.zeros((n, 2)); rate = np.zeros(n); trk = np.zeros(n, int); nt = 0
    for c in np.unique(code):
        ks = np.where(code == c)[0]
        cuts = np.where(np.diff(jd_utc[ks]) > 0.2)[0] + 1
        for idx in np.split(ks, cuts):
            trk[idx] = nt; nt += 1
            if len(idx) < 2:                       # single position: no along-track direction, isotropic weight
                uu[idx] = (1.0, 0.0); continue
            tt = (jd_utc[idx] - jd_utc[idx].mean()) * 86400
            x = (O["ra"][idx] - O["ra"][idx[0]] + 180) % 360 - 180
            x = x * np.cos(np.radians(O["dec"][idx])) * 3600; yv = (O["dec"][idx] - O["dec"][idx[0]]) * 3600
            vx, vy = np.polyfit(tt, x, 1)[0], np.polyfit(tt, yv, 1)[0]
            rate[idx] = np.hypot(vx, vy); uu[idx] = np.array([vx, vy]) / np.hypot(vx, vy)
    O.update(sig=sig, sig_cross=sig, sig_along=np.hypot(sig, rate * time_sigma), u=uu, rate=rate, track=trk)
    return O


def load(names, **kw):
    return build(parse80([os.path.join(NEOCPSAT, n + ".txt") for n in names]), **kw)


def rasa_rows(csv="photometry/measurements.csv", code="RAS", sigma=1.0, max_err=0.15, bin_s=None):
    """Positions measured on the RASA 11 photometry frames (ra_meas, dec_meas at jd_mid UTC).
    bin_s: normal points of that length (s) from a quadratic fit per bin; sigma is then their floor."""
    import pandas as pd
    d = pd.read_csv(csv)
    d = d[(d.mag_err < max_err) & (~d.blended)]
    rows = [(r.jd_mid, r.ra_meas, r.dec_meas, code, r.mag, "RASA11", "", sigma) for r in d.itertuples()]
    if not bin_s:
        return rows
    out = []
    jd = np.array([r[0] for r in rows]); ra = np.array([r[1] for r in rows]); de = np.array([r[2] for r in rows])
    b = np.floor((jd - jd[0]) * 86400 / bin_s).astype(int)
    for k in np.unique(b):
        m = b == k
        if m.sum() < 5:
            continue
        tm = jd[m].mean(); tt = jd[m] - tm
        cr = np.polyfit(tt, ra[m], 2); cd = np.polyfit(tt, de[m], 2)
        sr = np.std(ra[m] - np.polyval(cr, tt)) * 3600 * np.cos(np.radians(cd[-1])); sd = np.std(de[m] - np.polyval(cd, tt)) * 3600
        out.append((tm, cr[-1], cd[-1], code, np.nan, "RASA11", "", max(sigma, np.hypot(sr, sd) / np.sqrt(2 * m.sum()))))
    return out


def model_radec(state, obs_pos, earth_vel):
    """state (..., 6) geocentric J2000 at the observation times (TT); first-order light-time."""
    r = state[..., :3] - obs_pos
    tau = np.linalg.norm(r, axis=-1) / C_KMS
    r = r - (state[..., 3:] + earth_vel) * tau[..., None]
    d = np.linalg.norm(r, axis=-1)
    return np.degrees(np.arctan2(r[..., 1], r[..., 0])) % 360, np.degrees(np.arcsin(r[..., 2] / d)), d


def residuals(state, O):
    """O - C in arcsec: (dRA*cos(dec), dDec)."""
    ra, dec, _ = model_radec(state, O["obs_pos"], O["earth_vel"])
    dra = ((O["ra"] - ra + 180) % 360 - 180) * np.cos(np.radians(O["dec"])) * 3600
    return dra, (O["dec"] - dec) * 3600


def residuals_at(state, O):
    """O - C in arcsec rotated to along / cross track: returns (dra, dde, along, cross)."""
    dra, dde = residuals(state, O)
    ux, uy = O["u"][:, 0], O["u"][:, 1]
    return dra, dde, dra * ux + dde * uy, -dra * uy + dde * ux
