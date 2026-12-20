"""Build tumbling_3d.html: a self-contained page that plays the fitted tumbling state of Spektr-R against the light curve.

  src/build_viewer.py            uses data/tumble_final.npz (written by src/tumble_final.py)
The page integrates the same torque-free equations in the browser (RK4), so it needs only the initial state.
"""
import json, math, sys
import numpy as np
from astropy.time import Time
import tumble as TB, fit_tumble as FT


def build(par, mode_label, table, note, out="tumbling_3d.html"):
    D = TB.load_photometry()
    per = np.load("data/lc_periods.npz")
    mask = per["mask"]
    M = FT.Model(D, mask)
    c2, alb, _ = M.solve(par)
    R, B, w0, I = FT.attitude(par, np.array([0.0]))
    # initial quaternion of the principal frame, exactly as in FT.attitude
    Lp = I * w0; Lp = Lp / np.linalg.norm(Lp)
    Lin = TB.unit(par["ra"], par["dec"])
    f0 = math.radians(par["phi0"]); c0, s0 = math.cos(f0), math.sin(f0)
    Q0 = TB.frame_from_axis(Lin) @ np.array([[c0, -s0, 0], [s0, c0, 0], [0, 0, 1.0]]) @ TB.frame_from_axis(Lp).T
    q0 = TB.quat_from_matrix(Q0)
    # model curve, unsmeared, every 0.5 s, and through the exposures at every observation
    tmax = float(D["t"][-1])
    tg = np.arange(-12.0, tmax + 12.0, 0.5)
    S = np.array([np.interp(tg, D["t"], D["S"][:, k]) for k in range(3)]).T
    O = np.array([np.interp(tg, D["t"], D["O"][:, k]) for k in range(3)]).T
    flux, _ = M.full_curve(par, alb, tg, S, O)
    d = np.median(D["dist"]) * 1e3
    mag = lambda f: TB.MAG_SUN - 2.5 * np.log10(np.maximum(f, 1e-3) / (math.pi * d * d))
    Mall = FT.Model(D, np.ones(len(D["t"]), bool))
    fobs = Mall.basis(par) @ alb
    kind = np.where(mask, 0, np.where(D["good"], 1, 2))
    data = dict(
        subtitle=f"P13 Baihuashan · RASA 11 · 480 × 20 s · 17:05 → 19:55 UTC · range {np.median(D['dist']):,.0f} km · phase angle {np.median(D['phase']):.1f}° · {mode_label}",
        note=note, utc0=Time(D["jd"][0], format="jd", scale="utc").isot + "Z", tmax=tmax,
        att=dict(I=I.tolist(), q0=q0.tolist(), w0=w0.tolist(), B=B.ravel().tolist(), T0=FT.T0, L=Lin.tolist(),
                 P1=float(per["P1"]), P2=float(per["P2"])),
        geom=dict(F_DISH=TB.F_DISH, R_DISH=TB.R_DISH, R_MIRROR=TB.R_MIRROR, BUS_R=TB.BUS_R, BUS_X0=TB.BUS_X0, BUS_X1=TB.BUS_X1,
                  FOC_R=TB.FOC_R, FOC_X0=TB.FOC_X0, FOC_X1=TB.FOC_X1, PAN_W=TB.PAN_W, PAN_Y0=TB.PAN_Y0, PAN_Y1=TB.PAN_Y1,
                  PAN_X=TB.PAN_X, delta=float(par.get("delta", 0.0))),
        albedo=[float(a) for a in alb],
        sun=(D["S"].mean(0) / np.linalg.norm(D["S"].mean(0))).tolist(), obs=(D["O"].mean(0) / np.linalg.norm(D["O"].mean(0))).tolist(),
        lc=dict(t=np.round(D["t"], 2).tolist(), mag=np.round(D["mag"], 3).tolist(), kind=kind.tolist(), mmod=np.round(mag(fobs), 3).tolist()),
        model=dict(t0=float(tg[0]), dt=0.5, mag=np.round(mag(flux), 3).tolist()),
        table=table)
    html = open("src/viewer_template.html").read().replace("/*DATA*/", json.dumps(data, separators=(",", ":")))
    open(out, "w").write(html)
    print(f"wrote {out}  ({len(html) / 1e3:.0f} kB), chi2 {c2:.0f}")


if __name__ == "__main__":
    Z = np.load("data/tumble_final.npz", allow_pickle=True)
    build(Z["par"].item(), str(Z["label"]), [list(r) for r in Z["table"]], str(Z["note"]))
