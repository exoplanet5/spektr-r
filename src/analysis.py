"""Orbit history, the 2026 trajectory, per-revolution resonance diagnostics and ensemble statistics.

Joined trajectory (hourly, geocentric J2000, JD TT):
  2011-07-18 -> 2026-01-01  Bill Gray's TLEs (data/bg_eph_1h.npy)
  2026-01-01 -> 2026-12-19  this work: the linked fit of the January and Nov-Dec astrometry (precise model, force.py)
  2026-12-19 -> 2038-12     nominal prediction (data/nominal_pred.npz)
Outputs: data/traj_2026.npz (10-min states of 2026), data/unified_1h.npz, data/per_rev.csv / .npz, data/lunar_passes.csv,
data/perigees_2026.csv, data/ensemble_stats.npz.     Run from the project folder:  src/analysis.py
"""
import csv
import numpy as np
from astropy.time import Time
import dyn, force, orbit_diag as OD, common as C

PM = C.P_MOON
JD_2026 = Time("2026-01-01", scale="tt").jd


def traj_2026(step_min=10.0):
    """The 2026 trajectory from the linked fit (nominal = first row of data/fit_linked.npz)."""
    L = np.load("data/fit_linked.npz", allow_pickle=True)
    jd0 = float(L["jd0"]); p = L["p"][0]
    jd = np.arange(jd0, JD_2026 - 1e-9, -step_min / 1440.0)
    y = force.propagate(jd0, p[:6], jd, p[6:9], nmax=4)
    return jd[::-1], y[::-1], str(L["names"][0])


def res_angle(P):
    """Cumulative 3:1 angle in turns: 3 lunar revolutions minus one orbit, summed over revolutions."""
    return np.nancumsum(3 * P / PM - 1)


def per_rev_table(jd, y):
    orb = OD.per_orbit(jd, y)
    Pa = np.full(len(orb["t_apo"]), np.nan); Pa[1:] = np.diff(orb["t_apo"])
    Pa[Pa > 1.6 * np.nanmedian(Pa)] = np.nan             # a revolution was skipped (data gap)
    orb["P_apo"] = Pa
    orb["theta"] = orb["apo_lon"]
    return orb


def zone_exit(jd, P, lo=C.P_ZONE[0], hi=C.P_ZONE[1], n=5, stay=20):
    """End of the stay in the 3:1 zone: the apogee after the last revolution of the last run of at least `stay`
    revolutions whose n-revolution median period is inside the band (the first run counts whatever its length).
    NaN if the orbit is still in the zone at its end."""
    ok = np.isfinite(P)
    t, p = jd[ok], P[ok]
    if len(p) < n:
        return np.nan
    med = np.array([np.median(p[max(0, k - n + 1):k + 1]) for k in range(len(p))])
    inside = (med >= lo) & (med <= hi)
    resident = np.zeros(len(p), bool)
    k = 0
    while k < len(p):
        if inside[k]:
            j = k
            while j < len(p) and inside[j]:
                j += 1
            if j - k >= stay or k == 0:
                resident[k:j] = True
            k = j
        else:
            k += 1
    if resident[-1] or not resident.any():
        return np.nan if resident[-1] else t[0]
    return t[np.where(resident)[0][-1] + 1]


if __name__ == "__main__":
    # ---------------- 2026 from the linked fit
    jd26, y26, name = traj_2026()
    np.savez_compressed("data/traj_2026.npz", jd=jd26, y=y26, fit=name)
    print("2026 trajectory:", name, len(jd26), "states")
    L = np.load("data/fit_linked.npz", allow_pickle=True)
    for nm, p in zip(L["names"], L["p"]):                               # how much the variants differ at the deep perigees
        jq = np.arange(float(L["jd0"]), JD_2026, -1 / 144.0)
        yq = force.propagate(float(L["jd0"]), p[:6], jq, p[6:9], nmax=4)
        rq = np.linalg.norm(yq[:, :3], axis=1); k = np.argmin(rq)
        eq = OD.elements_moonplane(jq[::144], yq[::144])
        print(f"  {str(nm):24s} lowest perigee (10-min samples) {rq[k]:.0f} km on {C.utc(jq[k])}; e max {eq['e'].max():.4f}; "
              f"i min {eq['i'].min():.2f} deg")
    bg = np.load("data/bg_eph_1h.npy")
    k = np.argmin(abs(bg[:, 0] - (JD_2026 - 1 / 24)))
    i0 = np.argmin(abs(jd26 - bg[k, 0]))
    print(f"linked fit - Bill Gray TLE at {C.utc(bg[k, 0])}: {np.linalg.norm(y26[i0, :3] - bg[k, 1:4]):.0f} km")
    Npred = np.load("data/nominal_pred.npz", allow_pickle=True)
    h26 = slice(None, None, 6)                                       # hourly
    jd = np.concatenate([bg[:, 0], jd26[h26][1:], Npred["jd"][1:]])
    y = np.vstack([bg[:, 1:7], y26[h26][1:], Npred["y"][1:]])
    src = np.concatenate([np.zeros(len(bg), int), np.ones(len(jd26[h26]) - 1, int), np.full(len(Npred["jd"]) - 1, 2)])
    o = np.argsort(jd); jd, y, src = jd[o], y[o], src[o]
    el = OD.elements_moonplane(jd, y)
    rm, _ = dyn.moon_geo(jd)
    dM = np.linalg.norm(y[:, :3] - rm.T, axis=1)
    np.savez_compressed("data/unified_1h.npz", jd=jd, y=y.astype(np.float64), src=src, dM=dM,
                        **{k: el[k] for k in ("a", "e", "i", "raan", "argp", "q", "Q", "P", "I_moon", "w_moon", "node_moon", "kozai", "tiss")})
    print("unified:", C.utc(jd[0]), "->", C.utc(jd[-1]), len(jd))

    # ---------------- per revolution
    orb = per_rev_table(jd, y)
    orb["src"] = src[np.searchsorted(jd, orb["t_apo"]).clip(0, len(jd) - 1)]
    orb["phi"] = res_angle(orb["P_apo"])
    np.savez("data/per_rev.npz", **orb)
    with open("data/per_rev.csv", "w") as fp:
        w = csv.writer(fp)
        w.writerow(["apogee_utc", "year", "source", "P_apo_d", "a_km", "e", "i_eq_deg", "raan_deg", "argp_deg", "I_moonplane_deg",
                    "argp_moonplane_deg", "q_km", "Q_km", "theta_deg", "three_theta_deg", "cum_3to1_turns", "moon_dist_min_km",
                    "sqrt(1-e2)cosI", "tisserand"])
        yr = C.year(orb["t_apo"])
        for k in range(len(yr)):
            w.writerow([C.utc(orb["t_apo"][k]), f"{yr[k]:.3f}", ("Bill Gray TLE", "linked fit 2026", "prediction")[orb["src"][k]],
                        f"{orb['P_apo'][k]:.3f}", f"{orb['a_apo'][k]:.0f}", f"{orb['e_apo'][k]:.4f}", f"{orb['i_eq'][k]:.2f}",
                        f"{orb['raan'][k]:.2f}", f"{orb['argp'][k]:.2f}", f"{orb['I_moon'][k]:.2f}", f"{orb['w_moon'][k]:.1f}",
                        f"{orb['q'][k]:.0f}", f"{orb['Q'][k]:.0f}", f"{orb['theta'][k]:.1f}", f"{(3 * orb['theta'][k]) % 360:.1f}",
                        f"{orb['phi'][k]:.2f}", f"{orb['dmoon_min'][k]:.0f}", f"{orb['kozai'][k]:.3f}", f"{orb['tiss'][k]:.3f}"])
    for a, b, nm in ((2011.55, 2016.6, "2011-07 .. 2016-07"), (2016.6, 2019.0, "2016-08 .. 2018"), (2019.0, 2025.6, "2019 .. 2025-07"),
                     (2025.6, 2026.97, "2025-08 .. 2026-12"), (2026.97, 2036.0, "2027 .. 2035 (nominal)")):
        m = (yr >= a) & (yr < b) & np.isfinite(orb["P_apo"])
        dphi = np.nansum(3 * orb["P_apo"][m] / PM - 1)
        print(f"  {nm:24s} {m.sum():4d} rev  mean P {np.nanmean(orb['P_apo'][m]):.3f} d ({np.nanmin(orb['P_apo'][m]):.2f}-{np.nanmax(orb['P_apo'][m]):.2f})  "
              f"3:1 angle {dphi:+6.1f} turns  e {orb['e_apo'][m].min():.2f}-{orb['e_apo'][m].max():.2f}  q {orb['q'][m].min():.0f}-{orb['q'][m].max():.0f} km  "
              f"closest Moon {orb['dmoon_min'][m].min():.0f} km")

    # ---------------- perigees of 2026 (10-min trajectory) and lunar passes
    r = np.linalg.norm(y26[:, :3], axis=1)
    from scipy.signal import argrelmin
    kp = argrelmin(r, order=200)[0]
    el26 = OD.elements_moonplane(jd26, y26)
    with open("data/perigees_2026.csv", "w") as fp:
        w = csv.writer(fp)
        w.writerow(["perigee_utc", "radius_km", "altitude_km", "a_km", "e", "i_eq_deg", "raan_deg", "argp_deg", "I_moonplane_deg", "P_osc_d"])
        for k in kp:
            t = OD._refine(jd26, r, k, -1)[0]
            q = float(dyn.elements(y26[k, :3], y26[k, 3:])["q"])        # osculating perigee at the sample nearest perigee (< 5 min away)
            w.writerow([C.utc(t), f"{q:.0f}", f"{q - 6378.137:.0f}", f"{el26['a'][k]:.0f}", f"{el26['e'][k]:.4f}", f"{el26['i'][k]:.2f}",
                        f"{el26['raan'][k]:.2f}", f"{el26['argp'][k]:.2f}", f"{el26['I_moon'][k]:.2f}", f"{el26['P'][k]:.3f}"])
    qosc = dyn.elements(y26[kp, :3], y26[kp, 3:])["q"]
    klo = kp[np.argmin(qosc)]
    print(f"2026: {len(kp)} perigees, lowest {qosc.min():.0f} km ({qosc.min() - 6378.137:.0f} km altitude) on {C.utc(jd26[klo])}; "
          f"{np.sum(qosc < 10200)} below 10,200 km, {np.sum(qosc < 12000)} below 12,000 km; "
          f"e max {el26['e'].max():.4f}, i min {el26['i'].min():.2f} deg")
    enc = OD.encounters(jd, y, dmax=100e3)
    with open("data/lunar_passes.csv", "w") as fp:
        w = csv.writer(fp)
        w.writerow(["utc", "moon_distance_km", "side", "v_rel_kms", "da_km", "de", "di_deg", "dq_km", "source"])
        for e in enc:
            s = ("Bill Gray TLE", "linked fit 2026", "prediction")[src[np.searchsorted(jd, e["jd"]).clip(0, len(jd) - 1)]]
            w.writerow([e["utc"], f"{e['d']:.0f}", e["side"], f"{e['vrel']:.3f}", f"{e['da']:.0f}", f"{e['de']:+.4f}", f"{e['di']:+.2f}",
                        f"{e['dq']:+.0f}", s])
    print("lunar passes inside 100,000 km:", len(enc), "| closest before 2027:",
          min((e for e in enc if e["jd"] < 2461393.5), key=lambda e: e["d"])["utc"],
          f"{min(e['d'] for e in enc if e['jd'] < 2461393.5):.0f} km")
    for e in enc:
        if e["jd"] > 2461393.5 and e["d"] < 70e3:
            print(f"    {e['utc']}  {e['d'] / 1e3:5.1f}k km  {e['side']:14s} da {e['da'] / 1e3:+6.1f}k km  de {e['de']:+.3f}")

    # ---------------- ensemble statistics
    E = np.load("data/ensemble.npz", allow_pickle=True)
    ejd, tab, ev, jev, ejd0 = E["jd"], E["tab"], E["event"], E["event_jd"], float(E["jd0"])
    P = tab[:, :, 0].astype(float)
    ex = np.array([zone_exit(ejd[k], P[k]) for k in range(len(ejd))])
    end = np.where(ev == "none", float(E["jd1"]), jev)
    left = np.isfinite(ex)
    t_res = np.where(left, ex, end)                           # end of the 3:1 stay: exit, or the end of the orbit
    yrs = (t_res - ejd0) / 365.25
    print(f"3:1 zone (P {C.P_ZONE[0]}-{C.P_ZONE[1]} d): {left.sum()} of {len(ex)} leave it before their end; "
          f"{np.sum(~left & (ev == 'earth reentry'))} re-enter from inside it")
    print("  years in the zone from 2026-12-19, percentiles 5/25/50/75/95: " + " / ".join(f"{v:.1f}" for v in np.percentile(yrs, [5, 25, 50, 75, 95])))
    print("  nominal leaves on", C.utc(ex[0]) if left[0] else "never", "; ends:", ev[0], C.utc(jev[0]))
    for nm in ("earth reentry", "escape", "moon impact"):
        m = ev == nm
        print(f"  {nm:14s}: left the zone first {np.sum(m & left)} / {m.sum()};  time from leaving to the end (median): "
              f"{np.median((jev[m & left] - ex[m & left]) / 365.25) if (m & left).any() else float('nan'):.1f} yr")
    # spread of the ensemble about the nominal at common apogee numbers (in-track time and distance)
    np.savez("data/ensemble_stats.npz", exit_jd=ex, left=left, t_res=t_res, end_jd=end)
