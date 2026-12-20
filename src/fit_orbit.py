"""Orbit fits of Spektr-R (2011-037A) to the 2026 astrometry.

  novdec   2026 Nov 10 - Dec 19: 215 NEOCP positions (34 stations) + 17 P13 normal points from the RASA 11 photometry frames
           of Dec 19 (10-min means of 429 positions).  Nominal state + A1, and variants.  -> data/fit_novdec.npz
  jan      2026 Jan 7 - 18: 70 NEOCP positions.                                            -> data/fit_jan.npz
  linked   one trajectory through both arcs (epoch 2026 Dec 19.0 TT, integrated back 11.5 months through 39 perigees
           down to 9,400 km).  Variants: A1; A1 A2 A3.                                    -> data/fit_linked.npz

Force model: force.py (EGM96 4x4, Moon, Sun, Venus, Jupiter, Schwarzschild, shadowed A1/A2/A3).
Weights as Find_Orb: 0.5" per NEOCP position, 0.3" per P13 normal point, plus 1 s of timing along the track.
Run from the project folder:  src/fit_orbit.py novdec|jan|linked
"""
import sys, time
import numpy as np
from multiprocessing import Pool
import obs, fitarc, force

JD0 = fitarc.FO_JD0                       # 2026 Dec 19.0 TT
JD0_JAN = 2461053.5                       # 2026 Jan 13.0 TT
MODEL = dict(nmax=4)
P_FO = np.concatenate([fitarc.FO_STATE, [fitarc.FO_AMR * force.P_SRP, 0.0, 0.0]])


def obs_novdec(p13=True):
    rows = obs.parse80([f"{obs.NEOCPSAT}/{n}.txt" for n in obs.NOVDEC])
    if p13:
        rows += obs.rasa_rows(code="P13", bin_s=600.0, sigma=0.3)
    return obs.build(rows)


def obs_jan():
    return obs.load(obs.JAN)


def obs_linked():
    rows = obs.parse80([f"{obs.NEOCPSAT}/{n}.txt" for n in obs.JAN + obs.NOVDEC]) + obs.rasa_rows(code="P13", bin_s=600.0, sigma=0.3)
    return obs.build(rows)


def _run(job):
    name, which, kw = job
    O = {"novdec": obs_novdec, "novdec_nop13": lambda: obs_novdec(False), "jan": obs_jan, "linked": obs_linked}[which]()
    kw = dict(kw)
    jd0 = kw.pop("jd0", JD0); p0 = kw.pop("p0")
    t = time.time()
    f = fitarc.fit(name, O, jd0, p0, **kw)
    f["seconds"] = time.time() - t
    f["nobs"] = len(O["jd_tt"])
    return f


def save(path, out, jd0, O):
    np.savez(path, jd0=jd0, names=[o["name"] for o in out], p=np.array([o["p"] for o in out]), cov=out[0]["cov"],
             chi2=[o["chi2"] for o in out], nres=[o["nres"] for o in out], nfree=[o["nfree"] for o in out],
             rms=[o["rms"] for o in out], dra=out[0]["dra"], dde=out[0]["dde"], al=out[0]["al"], cr=out[0]["cr"],
             jd_utc=O["jd_utc"], code=O["code"], desig=O["desig"], rate=O["rate"], sig=O["sig"], track=O["track"])


def per_station(O, f):
    print("  station  n   along   cross (arcsec, mean O-C of the nominal)")
    for c in np.unique(O["code"]):
        m = O["code"] == c
        print(f"  {c}  {m.sum():3d}  {f['al'][m].mean():+6.2f}  {f['cr'][m].mean():+6.2f}")


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "novdec":
        O = obs_novdec()
        nom = _run(("nominal: state+A1", "novdec", dict(p0=P_FO, model=MODEL)))
        x = nom["p"]
        jobs = [("state+A1A2A3", "novdec", dict(p0=x, free=range(9), model=MODEL)),
                ("without P13", "novdec_nop13", dict(p0=x, model=MODEL)),
                ("uniform 0.5\"", "novdec", dict(p0=x, weights=0.5, model=MODEL)),
                ("no timing sigma", "novdec", dict(p0=x, weights="no timing", model=MODEL)),
                ("EGM96 8x8", "novdec", dict(p0=x, model=dict(nmax=8))),
                ("J2 only (dyn2)", "novdec", dict(p0=x, model="j2")),
                ("gravity only", "novdec", dict(p0=np.concatenate([x[:6], [0, 0, 0]]), free=range(6), model=MODEL))]
        with Pool(len(jobs)) as pool:
            out = [nom] + pool.map(_run, jobs, chunksize=1)
        save("data/fit_novdec.npz", out, JD0, O)
        per_station(O, nom)
        d = np.array([o["p"] for o in out[1:5]]) - x
        print("variants 1-4 from the nominal at epoch: pos", np.round(np.linalg.norm(d[:, :3], axis=1), 2), "km; vel",
              np.round(np.linalg.norm(d[:, 3:6], axis=1) * 1e6, 2), "mm/s")
        print("nominal:", fitarc.elements_line(JD0, x))
        r, raw = fitarc.residuals(P_FO, O, JD0, model=MODEL)
        print(f"Find_Orb state and AMR in this model: chi2 {r @ r:.0f}, rms {np.sqrt(np.mean(raw['dra']**2 + raw['dde']**2)):.2f}\"; "
              f"nominal - Find_Orb: {np.linalg.norm(x[:3] - P_FO[:3]):.2f} km, {np.linalg.norm(x[3:6] - P_FO[3:6]) * 1e6:.1f} mm/s")
    elif what == "jan":
        O = obs_jan()
        N = np.load("data/fit_novdec.npz")
        y = force.propagate(JD0, N["p"][0, :6], [JD0, JD0_JAN], N["p"][0, 6:9], **MODEL)[-1]     # start: Nov-Dec orbit carried back
        p0 = np.concatenate([y, N["p"][0, 6:9]])
        r, raw = fitarc.residuals(p0, O, JD0_JAN, model=MODEL)
        print(f"Nov-Dec nominal carried back to January: mean O-C RA {raw['dra'].mean():+.0f}\" Dec {raw['dde'].mean():+.0f}\", "
              f"rms {np.sqrt(np.mean(raw['dra']**2 + raw['dde']**2)):.0f}\"")
        nom = _run(("jan: state+A1", "jan", dict(p0=p0, jd0=JD0_JAN, model=MODEL)))
        g = _run(("jan: gravity only", "jan", dict(p0=np.concatenate([nom["p"][:6], [0, 0, 0]]), free=range(6), jd0=JD0_JAN, model=MODEL)))
        save("data/fit_jan.npz", [nom, g], JD0_JAN, O)
        np.save("data/novdec_at_jan.npy", p0)
        print("jan fit:", fitarc.elements_line(JD0_JAN, nom["p"]))
        print("carried:", fitarc.elements_line(JD0_JAN, p0))
        print(f"carried - fitted at 2026 Jan 13.0 TT: {np.linalg.norm(p0[:3] - nom['p'][:3]):.0f} km")
    elif what == "linked":
        O = obs_linked()
        N = np.load("data/fit_novdec.npz")
        x = N["p"][0]
        a = _run(("linked: state+A1", "linked", dict(p0=x, model=MODEL, max_nfev=40)))
        save("data/fit_linked.npz", [a], JD0, O)
        b = _run(("linked: state+A1A2A3", "linked", dict(p0=a["p"], free=range(9), model=MODEL, max_nfev=40)))
        out = [b, a]                                    # nominal first: the better of the two is decided in the README
        save("data/fit_linked.npz", out, JD0, O)
        jan = O["jd_utc"] < 2461100
        for o in out:
            print(f"{o['name']:24s} rms Jan {np.sqrt(np.mean(o['dra'][jan]**2 + o['dde'][jan]**2)):.2f}\"  "
                  f"Nov-Dec {np.sqrt(np.mean(o['dra'][~jan]**2 + o['dde'][~jan]**2)):.2f}\"  {o['seconds']:.0f}s")
