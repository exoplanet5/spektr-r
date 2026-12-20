"""Orbit figures 01-06.  Needs src/analysis.py, src/predict.py run, src/predict_tests.py.

  src/plot_orbit.py [1 2 3 4 5 6]
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from astropy.time import Time
import dyn, common as C, orbit_diag as OD

S = C.style()
PM, PRES = C.P_MOON, C.P_RES
COL = {0: "#4fc3f7", 1: "#ffd54f", 2: "#ff8a80"}                 # Bill Gray, 2026 fit, prediction
NAME = {0: "Bill Gray TLEs", 1: "2026 linked fit", 2: "prediction"}
T_PRED = 2026.965
yr = lambda s: Time(s).decimalyear
TITLE = "Spektr-R (RadioAstron) 2011-037A"


def load():
    o = dict(np.load("data/per_rev.npz"))
    o["yr"] = C.year(o["t_apo"])
    return o


def ensemble():
    E = np.load("data/ensemble.npz", allow_pickle=True)
    t = T_PRED + (E["jd"] - float(E["jd0"])) / 365.25
    return E, t


def shade(ax, x0, x1):
    ax.axvspan(max(x0, 2026.0), min(x1, T_PRED), color=COL[1], alpha=0.07, lw=0)
    if x1 > T_PRED:
        ax.axvline(T_PRED, color=S.DANGER, ls="--", lw=0.9)
    ax.set_xlim(x0, x1)


def fig1():
    o = load(); E, te = ensemble()
    X0, X1 = 2011.4, 2032.2
    fig = plt.figure(figsize=(16, 10.6))
    C.header(fig, f"{TITLE} · orbit 2011 → 2032",
             "one point per revolution · Bill Gray TLEs to 2025 · 2026 from the linked astrometric fit · after 2026-12-19: nominal prediction and ensemble", "")
    gs = fig.add_gridspec(5, 1, left=0.06, right=0.985, top=0.905, bottom=0.065, hspace=0.13)
    c = [COL[k] for k in o["src"]]
    tab = E["tab"]; alive = np.isfinite(tab[:, :, 0])

    def band(ax, col, scale=1.0, lo=5, hi=95):
        """5-95 % band of the ensemble on a yearly-quarter grid."""
        g = np.arange(T_PRED, X1, 0.125)
        q = np.full((len(g), 3), np.nan)
        v = tab[:, :, col] * scale
        for i, a in enumerate(g):
            m = (te >= a) & (te < a + 0.125) & np.isfinite(v)
            if m.sum() > 20:
                q[i] = np.percentile(v[m], [lo, 50, hi])
        ax.fill_between(g + 0.0625, q[:, 0], q[:, 2], color=COL[2], alpha=0.16, lw=0)

    ax = fig.add_subplot(gs[0])
    ax.axhspan(*C.P_ZONE, color="#cfd6dd", alpha=0.06, lw=0)
    for (p, q) in ((3, 1), (10, 3), (11, 4), (7, 2), (5, 2)):
        ax.axhline(PM * q / p, color=S.SUN if (p, q) == (3, 1) else S.FGDIM, ls="--", lw=0.8 if (p, q) == (3, 1) else 0.5)
        ax.text(X1 + 0.08, PM * q / p, f"{p}:{q}", color=S.SUN if (p, q) == (3, 1) else S.FGDIM, fontsize=6.8, va="center", clip_on=False)
    ax.plot(o["yr"], o["P_apo"], "-", color=(1, 1, 1, 0.2), lw=0.5)
    ax.scatter(o["yr"], o["P_apo"], c=c, s=6, zorder=5)
    ax.set_ylim(7.6, 11.2); ax.set_ylabel("period,\napogee to apogee [d]"); shade(ax, X0, X1); ax.tick_params(labelbottom=False)
    for k in (0, 1, 2):
        ax.scatter([], [], color=COL[k], s=14, label=NAME[k])
    ax.legend(fontsize=7.5, loc="upper left", ncol=3)

    ax = fig.add_subplot(gs[1])
    ax.plot(o["yr"], o["phi"], color="#cfd6dd", lw=1.0)
    ax.scatter(o["yr"], o["phi"], c=c, s=4, zorder=5)
    ax.set_ylabel("3:1 angle, cumulative\n[turns]"); shade(ax, X0, X1); ax.tick_params(labelbottom=False)
    S.label(ax, 2013.4, -1.5, "inside 3:1, P ≈ 8.6 d", size=7.8, ha="left", color=S.FGDIM)
    S.label(ax, 2022.3, -4.5, "outside 3:1, P ≈ 9.5 d", size=7.8, ha="right", color=S.FGDIM)

    ax = fig.add_subplot(gs[2])
    ax.axhspan(356.4, 406.7, color="#cfd6dd", alpha=0.13, lw=0)
    S.label(ax, X0 + 0.15, 381, "Moon", color="#cfd6dd", size=7.2, va="center")
    ax.axhline(42.164, color=S.FGDIM, lw=0.5, ls=":"); S.label(ax, X0 + 0.15, 47, "GEO", color=S.FGDIM, size=7, va="center")
    ax.axhline(6.378 + 0.12, color=S.DANGER, lw=0.6, ls=":"); S.label(ax, X0 + 0.15, 7.4, "re-entry", color=S.DANGER, size=7, va="center")
    band(ax, 7, 1e-3)
    ax.plot(o["yr"], o["Q"] / 1e3, color="#ffab91", lw=0.9, label="apogee")
    ax.plot(o["yr"], o["q"] / 1e3, color="#80cbc4", lw=0.9, label="perigee")
    ax.set_yscale("log"); ax.set_ylim(5.5, 520); ax.set_ylabel("geocentric distance\n[10³ km]"); shade(ax, X0, X1)
    ax.tick_params(labelbottom=False); ax.legend(fontsize=7.5, loc="center left", ncol=2, bbox_to_anchor=(0.0, 0.62))

    ax = fig.add_subplot(gs[3])
    band(ax, 2)
    ax.plot(o["yr"], o["e_apo"], color="#ce93d8", lw=0.9, label="e")
    ax.plot(o["yr"], o["kozai"], color="#fff59d", lw=0.9, label="√(1−e²)·cos I")
    ax.set_ylim(0, 1); ax.set_ylabel("e,  √(1−e²)·cos I"); shade(ax, X0, X1); ax.tick_params(labelbottom=False)
    ax.legend(fontsize=7.5, loc="lower left", ncol=2)

    ax = fig.add_subplot(gs[4])
    ax.plot(o["yr"], o["i_eq"], color="#a5d6a7", lw=0.9, label="i to the equator")
    ax.plot(o["yr"], o["I_moon"], color="#81d4fa", lw=0.9, ls="--", label="I to the Moon's orbit plane")
    ax.set_ylim(0, 95); ax.set_yticks(np.arange(0, 91, 30)); ax.set_ylabel("inclination [deg]"); shade(ax, X0, X1)
    ax.set_xticks(np.arange(2012, 2033, 2)); ax.set_xlabel("year"); ax.legend(fontsize=7.5, loc="lower left", ncol=2)
    C.credit(fig, extra="red band: 5–95 % of 305 ensemble orbits")
    C.save_fig(fig, "plots/01_orbit_2011_2032.png")


def fig2():
    U = np.load("data/unified_1h.npz")
    T = np.load("data/traj_2026.npz", allow_pickle=True)
    L = np.load("data/fit_linked.npz", allow_pickle=True)
    jd, y = T["jd"], T["y"]
    t = C.year(jd)
    el = OD.elements_moonplane(jd, y)
    r = np.linalg.norm(y[:, :3], axis=1)
    from scipy.signal import argrelmin
    kp = argrelmin(r, order=200)[0]
    arcs = ((yr("2026-01-07"), yr("2026-01-18")), (yr("2026-11-10"), yr("2026-12-20")))
    fig = plt.figure(figsize=(16, 10.2))
    C.header(fig, f"{TITLE} · orbit evolution in 2026",
             "one trajectory through the January and Nov–Dec astrometry · osculating elements every 10 min · dots: perigees", "")
    gs = fig.add_gridspec(4, 2, left=0.06, right=0.985, top=0.905, bottom=0.07, hspace=0.14, wspace=0.16)
    mticks = [yr(f"2026-{m:02d}-01") for m in range(1, 13)] + [yr("2027-01-01")]
    mlab = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec", ""]

    def deco(ax, last=False):
        for a, b in arcs:
            ax.axvspan(a, b, color=COL[1], alpha=0.16, lw=0)
        ax.set_xlim(mticks[0], mticks[-1]); ax.set_xticks(mticks)
        ax.set_xticklabels(mlab if last else [])

    ax = fig.add_subplot(gs[0, 0])
    ax.plot(t, el["P"], color="#cfd6dd", lw=0.6)
    ax.plot(t[kp], el["P"][kp], "o", color=S.ACCENT, ms=3.5)
    ax.axhline(PRES, color=S.SUN, ls="--", lw=0.8); S.label(ax, mticks[0] + 0.01, PRES + 0.07, "3:1 with the Moon, 9.107 d", color=S.SUN, size=7.5)
    ax.set_ylabel("osculating period [d]"); ax.set_ylim(7.9, 10.6); deco(ax)
    S.label(ax, np.mean(arcs[0]), 10.42, "Jan 7–18\n70 pos.", size=7, ha="center", va="top", color=COL[1])
    S.label(ax, np.mean(arcs[1]), 10.42, "Nov 10 – Dec 19\n232 pos.", size=7, ha="center", va="top", color=COL[1])

    ax = fig.add_subplot(gs[1, 0])
    ax.plot(t, el["e"], color="#ce93d8", lw=0.9)
    ax.set_ylabel("eccentricity"); deco(ax)
    k = np.argmax(el["e"]); S.label(ax, t[k], el["e"][k] - 0.012, f"e = {el['e'][k]:.3f}", size=7.5, ha="center", va="top")

    ax = fig.add_subplot(gs[2, 0])
    r = r.copy(); r[kp] = dyn.elements(y[kp, :3], y[kp, 3:])["q"]         # osculating perigee at the sample nearest perigee
    ax.plot(t[kp], r[kp] / 1e3, "o-", color="#80cbc4", ms=3.5, lw=0.9)
    ax.axhline(42.164, color=S.FGDIM, lw=0.5, ls=":"); S.label(ax, mticks[0] + 0.01, 43.2, "GEO", color=S.FGDIM, size=7)
    klo = kp[np.argmin(r[kp])]
    S.label(ax, t[klo], r[klo] / 1e3 - 2.2, f"{r[klo]:,.0f} km\n({r[klo] - 6378.137:,.0f} km alt.)\n{C.utc(jd[klo], 10)}", size=7.5, ha="center", va="top")
    ax.set_ylim(0, 46); ax.set_ylabel("perigee radius [10³ km]"); deco(ax)

    ax = fig.add_subplot(gs[3, 0])
    ax.plot(t, r / 1e3, color=(1, 1, 1, 0.25), lw=0.4)
    rm, _ = dyn.moon_geo(jd); dM = np.linalg.norm(y[:, :3] - rm.T, axis=1)
    ax.plot(t, dM / 1e3, color="#ffab91", lw=0.7, label="distance to the Moon")
    ax.plot([], [], color=(1, 1, 1, 0.4), lw=0.6, label="distance to the Earth")
    ax.set_ylim(0, 760); ax.set_ylabel("distance [10³ km]"); deco(ax, last=True); ax.legend(fontsize=7.5, loc="upper right", ncol=2)

    ax = fig.add_subplot(gs[0, 1])
    ax.plot(t, el["i"], color="#a5d6a7", lw=0.9, label="i to the equator")
    ax.plot(t, el["I_moon"], color="#81d4fa", lw=0.9, ls="--", label="I to the Moon's orbit plane")
    ax.plot(t, el["i_ecl"], color="#fff59d", lw=0.9, ls=":", label="i to the ecliptic")
    ax.set_ylim(0, 95); ax.set_yticks(np.arange(0, 91, 30)); ax.set_ylabel("inclination [deg]"); deco(ax); ax.legend(fontsize=7.2, loc="upper right")

    ax = fig.add_subplot(gs[1, 1])
    ax.plot(t, el["raan"], ".", color="#a5d6a7", ms=0.6)
    ax.plot(t, el["argp"], ".", color="#ffab91", ms=0.6)
    ax.plot(t, el["w_moon"], ".", color="#81d4fa", ms=0.6)
    for cc, nm in (("#a5d6a7", "Ω (equator)"), ("#ffab91", "ω (equator)"), ("#81d4fa", "ω in the Moon's plane")):
        ax.plot([], [], "o", color=cc, ms=4, label=nm)
    ax.set_ylim(0, 360); ax.set_yticks(np.arange(0, 361, 90)); ax.set_ylabel("node, perigee [deg]"); deco(ax); ax.legend(fontsize=7.2, loc="center right")

    ax = fig.add_subplot(gs[2, 1])
    ax.plot(t, el["kozai"], color="#fff59d", lw=0.9, label="√(1−e²)·cos I (Moon's plane)")
    ax.plot(t, el["tiss"] / 3.0, color="#ce93d8", lw=0.6, label="Tisserand parameter / 3")
    ax.set_ylim(0, 1); ax.set_ylabel("integrals"); deco(ax); ax.legend(fontsize=7.2, loc="upper right")

    # residuals of the linked fit
    ax = fig.add_subplot(gs[3, 1])
    tu = C.year(L["jd_utc"])
    res = np.hypot(L["dra"], L["dde"])
    ax.plot(tu, L["dra"], ".", color="#4fc3f7", ms=3, label="RA·cos δ")
    ax.plot(tu, L["dde"], ".", color="#ffab91", ms=3, label="Dec")
    ax.axhline(0, color=(1, 1, 1, 0.3), lw=0.6)
    ax.set_ylabel("O − C [arcsec]"); deco(ax, last=True); ax.legend(fontsize=7.2, loc="upper center", ncol=2)
    lim = max(4.0, np.percentile(np.abs(np.concatenate([L["dra"], L["dde"]])), 99) * 1.2); ax.set_ylim(-lim, lim)
    S.label(ax, mticks[6], lim * 0.72, f"{str(L['names'][0]).replace('linked: ', '')}: rms {np.sqrt(np.mean(res**2)):.2f}\" over {len(res)} positions", size=7.5, ha="center")
    C.credit(fig)
    C.save_fig(fig, "plots/02_orbit_2026.png")


def fig3():
    T = np.load("data/traj_2026.npz", allow_pickle=True)
    jd, y = T["jd"], T["y"]
    t = C.year(jd)
    rot, rm = C.rotating(jd, y[:, :3])
    fig = plt.figure(figsize=(16, 6.6))
    fig.text(0.012, 0.965, f"{TITLE} · trajectory in 2026", color="#cfd6dd", fontsize=13, fontweight="bold", va="center")
    fig.text(0.012, 0.925, "geocentric J2000 (left, middle) and the frame turning with the Moon (right) · colour: month", color=S.FGDIM, fontsize=10.5, va="center")
    gs = fig.add_gridspec(1, 3, left=0.05, right=0.93, top=0.84, bottom=0.12, wspace=0.2)
    cm = plt.get_cmap("turbo")
    from matplotlib.collections import LineCollection
    norm = plt.Normalize(t[0], t[-1])

    def lc(ax, a, b):
        pts = np.column_stack([a, b])[::3].reshape(-1, 1, 2)
        seg = np.concatenate([pts[:-1], pts[1:]], axis=1)
        col = LineCollection(seg, cmap=cm, norm=norm, lw=0.6, alpha=0.9)
        col.set_array(t[::3][:-1]); ax.add_collection(col)
        return col

    th = np.linspace(0, 2 * np.pi, 400)
    for i, (a, b, la, lb, ttl) in enumerate(((0, 1, "X", "Y", "equatorial plane, from the north"), (0, 2, "X", "Z", "from the −Y side, north up"))):
        ax = fig.add_subplot(gs[i])
        lc(ax, y[:, a] / 1e3, y[:, b] / 1e3)
        ax.plot(0, 0, "o", color=S.ACCENT, ms=6)
        ax.plot(rm[::24, a] / 1e3, rm[::24, b] / 1e3, color=(1, 1, 1, 0.18), lw=0.5)
        ax.set_aspect("equal", adjustable="box"); ax.set_xlim(-420, 420); ax.set_ylim(-420, 420)
        ax.set_xlabel(f"{la} [10³ km]"); ax.set_ylabel(f"{lb} [10³ km]"); ax.set_title(ttl, color=S.FGDIM, fontsize=9.5)
        S.label(ax, 400, 385, "Moon's path", color=S.FGDIM, size=7.2, ha="right")
    ax = fig.add_subplot(gs[2])
    col = lc(ax, rot[:, 0] / 1e3, rot[:, 1] / 1e3)
    ax.plot(0, 0, "o", color=S.ACCENT, ms=6); S.label(ax, -12, -22, "Earth", size=7.5, ha="right", va="top")
    dm = np.linalg.norm(rm, axis=1)
    ax.plot([dm.min() / 1e3, dm.max() / 1e3], [0, 0], color="#cfd6dd", lw=3, solid_capstyle="round"); S.label(ax, 384, -22, "Moon", size=7.5, ha="center", va="top")
    ax.add_patch(plt.Circle((384.4, 0), 61.5, fill=False, ec=(1, 1, 1, 0.3), lw=0.7, ls=":"))
    ax.set_aspect("equal", adjustable="box"); ax.set_xlim(-420, 470); ax.set_ylim(-445, 445)
    ax.set_xlabel("toward the Moon [10³ km]"); ax.set_ylabel("in the Moon's orbit plane [10³ km]")
    ax.set_title("frame turning with the Moon", color=S.FGDIM, fontsize=9.5)
    cax = fig.add_axes([0.945, 0.16, 0.012, 0.64])
    cb = fig.colorbar(col, cax=cax); cb.set_ticks([yr(f"2026-{m:02d}-01") for m in range(1, 13)])
    cb.set_ticklabels(["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]); cb.ax.tick_params(labelsize=7.5)
    C.credit(fig, extra="dotted circle: the Moon's Hill sphere")
    C.save_fig(fig, "plots/03_trajectory_2026.png")


def fig4():
    o = load()
    ib = np.load("data/ibex_eph_1h.npy")
    parts = np.split(np.arange(len(ib)), np.where(np.diff(ib[:, 0]) > 0.5)[0] + 1)
    oi = [OD.per_orbit(ib[p, 0], ib[p, 1:7]) for p in parts]
    U = np.load("data/unified_1h.npz")
    X0, X1 = 2018.0, 2032.2
    fig = plt.figure(figsize=(16, 10.2))
    C.header(fig, f"{TITLE} · the 3:1 resonance with the Moon, against IBEX",
             "θ = longitude of the apogee minus the Moon's, at each apogee, in the Moon's orbit plane · locked 3:1 = three fixed values of θ", "")
    gs = fig.add_gridspec(4, 2, left=0.06, right=0.985, top=0.905, bottom=0.07, hspace=0.15, wspace=0.17, width_ratios=[2.2, 1])
    gr = gs[:, 1].subgridspec(2, 1, hspace=0.2)
    c = [COL[k] for k in o["src"]]
    IB = "#b39ddb"

    ax = fig.add_subplot(gs[0, 0])
    ax.axhspan(*C.P_ZONE, color="#cfd6dd", alpha=0.06, lw=0)
    ax.axhline(PRES, color=S.SUN, ls="--", lw=0.8)
    ax.plot(o["yr"], o["P_apo"], "-", color=(1, 1, 1, 0.2), lw=0.5); ax.scatter(o["yr"], o["P_apo"], c=c, s=7, zorder=5)
    for q in oi:
        ax.plot(C.year(q["t_apo"][1:]), np.diff(q["t_apo"]), color=IB, lw=1.0)
    ax.plot([], [], color=IB, lw=1.2, label="IBEX"); ax.scatter([], [], color=COL[0], s=12, label="Spektr-R")
    ax.set_ylim(7.6, 11.2); ax.set_ylabel("period [d]"); shade(ax, X0, X1); ax.tick_params(labelbottom=False); ax.legend(fontsize=7.5, loc="upper left", ncol=2)

    ax = fig.add_subplot(gs[1, 0])
    ax.scatter(o["yr"], (o["theta"] + 60) % 120 - 60, c=c, s=7, zorder=5)
    for q in oi:
        ax.plot(C.year(q["t_apo"]), (q["apo_lon"] + 60) % 120 - 60, ".", color=IB, ms=3)
    ax.set_ylim(-62, 62); ax.set_yticks([-60, -30, 0, 30, 60]); ax.set_ylabel("θ folded to ±60° [deg]"); shade(ax, X0, X1); ax.tick_params(labelbottom=False)
    S.label(ax, X0 + 0.15, 51, "0° = the Moon in line with the apogee", size=7.5, color=S.FGDIM)

    ax = fig.add_subplot(gs[2, 0])
    k0 = np.argmin(abs(o["yr"] - X0))
    ax.plot(o["yr"], o["phi"] - o["phi"][k0], color="#cfd6dd", lw=0.9); ax.scatter(o["yr"], o["phi"] - o["phi"][k0], c=c, s=4, zorder=5)
    for q in oi:
        ph = np.cumsum(3 * np.diff(q["t_apo"]) / PM - 1); ax.plot(C.year(q["t_apo"][1:]), ph, color=IB, lw=1.2)
    ax.set_ylabel("3:1 angle, cumulative\n[turns]"); shade(ax, X0, X1); ax.tick_params(labelbottom=False)

    ax = fig.add_subplot(gs[3, 0])
    ax.scatter(o["yr"], o["dmoon_min"] / 1e3, c=c, s=7, zorder=5)
    for q in oi:
        ax.plot(C.year(q["t_apo"]), q["dmoon_min"] / 1e3, ".", color=IB, ms=3)
    ax.axhline(61.5, color=(1, 1, 1, 0.3), ls=":", lw=0.7); S.label(ax, X0 + 0.15, 66, "Hill sphere of the Moon", size=7.2, color=S.FGDIM)
    ax.set_ylim(0, 260); ax.set_ylabel("closest Moon distance\neach revolution [10³ km]"); shade(ax, X0, X1); ax.set_xlabel("year")
    ax.set_xticks(np.arange(2018, 2033, 2))

    def rot_panel(ax, jd, y, col, title):
        xyz, rm = C.rotating(jd, y[:, :3])
        ax.plot(xyz[:, 0] / 1e3, xyz[:, 1] / 1e3, color=col, lw=0.5, alpha=0.9)
        ax.plot(0, 0, "o", color=S.ACCENT, ms=5); ax.plot(384.4, 0, "o", color="#cfd6dd", ms=4.5)
        ax.add_patch(plt.Circle((384.4, 0), 61.5, fill=False, ec=(1, 1, 1, 0.3), lw=0.7, ls=":"))
        ax.set_aspect("equal", adjustable="box"); ax.set_xlim(-420, 470); ax.set_ylim(-445, 445)
        ax.set_title(title, color=S.FGDIM, fontsize=9.2)

    ax = fig.add_subplot(gr[0])
    m = (ib[:, 0] >= Time("2024-01-01").jd) & (ib[:, 0] < Time("2025-01-01").jd)
    rot_panel(ax, ib[m, 0], ib[m, 1:7], IB, "IBEX · 2024 · frame turning with the Moon")
    ax = fig.add_subplot(gr[1])
    m = (U["jd"] >= Time("2026-01-01").jd) & (U["jd"] < Time("2027-01-01").jd)
    rot_panel(ax, U["jd"][m], U["y"][m], COL[1], "Spektr-R · 2026 · same frame")
    ax.set_xlabel("toward the Moon [10³ km]")
    C.credit(fig)
    C.save_fig(fig, "plots/04_resonance_3to1.png")


def fig5():
    E, te = ensemble()
    ST = np.load("data/ensemble_stats.npz")
    TT = np.load("data/predict_tests.npz", allow_pickle=True)
    ev, jev, jd0 = E["event"], E["event_jd"], float(E["jd0"])
    ye = T_PRED + (jev - jd0) / 365.25
    n = len(ev)
    fig = plt.figure(figsize=(16, 9.6))
    C.header(fig, f"{TITLE} · fate of 305 orbits, 2026 → 2126",
             "nominal + 4 fit variants + 300 Monte-Carlo orbits · AMR scattered by 10 % · EGM96 4×4, Moon, Sun, Venus, Jupiter, SRP", "")
    gs = fig.add_gridspec(2, 3, left=0.055, right=0.985, top=0.895, bottom=0.085, hspace=0.3, wspace=0.24)
    OC = {"earth reentry": "#ff8a80", "escape": "#4fc3f7", "moon impact": "#fff59d"}
    ON = {"earth reentry": "re-entry", "escape": "left the Earth–Moon system", "moon impact": "lunar impact"}

    ax = fig.add_subplot(gs[0, :2])
    g = np.linspace(T_PRED, 2127, 1200)
    base = np.zeros(len(g))
    for nm in ("earth reentry", "escape", "moon impact"):
        f = np.array([np.mean((ev == nm) & (ye <= x)) for x in g]) * 100
        ax.fill_between(g, base, base + f, color=OC[nm], alpha=0.75, lw=0, label=f"{ON[nm]}: {np.sum(ev == nm)} ({100 * np.mean(ev == nm):.0f} %)")
        base += f
    ax.fill_between(g, base, 100, color="#cfd6dd", alpha=0.18, lw=0, label=f"still orbiting the Earth in 2126: {np.sum(ev == 'none')}")
    ax.set_xscale("function", functions=(lambda x: np.log10(np.maximum(x - 2026.0, 0.5)), lambda u: 2026.0 + 10**u))
    tk = [2027, 2028, 2029, 2030, 2032, 2035, 2040, 2050, 2070, 2100, 2126]
    ax.set_xticks(tk); ax.set_xticklabels([str(v) for v in tk]); ax.set_xlim(2027, 2127); ax.set_ylim(0, 100)
    ax.set_ylabel("share of orbits [%]"); ax.set_xlabel("year (logarithmic from 2026)"); ax.legend(fontsize=7.8, loc="upper left")
    half = g[np.argmax(base >= 50)]
    ax.axvline(half, color=(1, 1, 1, 0.4), lw=0.7, ls=":"); S.label(ax, half, 93, f"half gone by {half:.0f}", size=7.5, ha="center")

    ax = fig.add_subplot(gs[0, 2])
    yz = (ST["t_res"] - jd0) / 365.25
    bins = np.logspace(np.log10(1.5), 2, 28)
    left = ST["left"]
    ax.hist([yz[left], yz[~left & (ev == "earth reentry")]], bins=bins, stacked=True, color=["#b39ddb", "#ff8a80"],
            label=["leaves the 3:1 zone", "re-enters from inside it"])
    ax.set_xscale("log"); ax.set_xticks([2, 5, 10, 20, 50, 100]); ax.set_xticklabels(["2", "5", "10", "20", "50", "100"])
    ax.set_xlabel("years in the 3:1 zone after 2026-12-19"); ax.set_ylabel("orbits"); ax.legend(fontsize=7.5, loc="upper right")
    S.label(ax, 0.97, 0.70, f"median {np.median(yz):.1f} yr\nnominal {yz[0]:.1f} yr", size=7.8, transform=ax.transAxes, ha="right")

    ax = fig.add_subplot(gs[1, 0])
    q29 = TT["main_q29"]; amr = E["amr"]
    re29 = (ev == "earth reentry") & (ye < 2030.6)
    ax.scatter(amr[~re29] * 1e3, q29[~re29] / 1e3, s=9, color="#cfd6dd", alpha=0.8, label="survives the 2029–30 minimum")
    ax.scatter(amr[re29] * 1e3, np.full(re29.sum(), 6.5), s=14, color="#ff8a80", marker="v", label="re-enters in 2029–30")
    ax.axhline(6.498, color=S.DANGER, lw=0.6, ls=":")
    ax.axvline(amr[0] * 1e3, color=S.SUN, lw=0.7, ls="--"); S.label(ax, amr[0] * 1e3 + 0.05, 21.5, "fitted AMR", color=S.SUN, size=7.5)
    ax.set_xlabel("AMR = Cr·A/m  [10⁻³ m²/kg]"); ax.set_ylabel("lowest perigee radius,\n2028-12 → 2030-07 [10³ km]"); ax.set_ylim(5.5, 23)
    ax.legend(fontsize=7.5, loc="upper left")

    ax = fig.add_subplot(gs[1, 1])
    tab = E["tab"]
    for k in range(5, n, 3):
        m = np.isfinite(tab[k, :, 7]) & (te[k] < 2031.5)
        ax.plot(te[k][m], tab[k, m, 7] / 1e3, color=(1, 0.54, 0.5, 0.13), lw=0.5)
    m = np.isfinite(tab[0, :, 7]) & (te[0] < 2031.5)
    ax.plot(te[0][m], tab[0, m, 7] / 1e3, color="#ffffff", lw=1.0, label="nominal")
    ax.axhline(6.498, color=S.DANGER, lw=0.6, ls=":"); S.label(ax, 2027.05, 6.9, "re-entry", color=S.DANGER, size=7)
    ax.set_yscale("log"); ax.set_ylim(5.5, 120); ax.set_xlim(2027, 2031.5); ax.set_xlabel("year"); ax.set_ylabel("perigee radius each revolution [10³ km]")
    ax.set_xticks([2027, 2028, 2029, 2030, 2031])
    ax.set_yticks([6, 10, 20, 40, 80]); ax.set_yticklabels(["6", "10", "20", "40", "80"]); ax.legend(fontsize=7.5, loc="upper right")

    ax = fig.add_subplot(gs[1, 2])
    cases = [("main", "main run"), ("step", "half step"), ("state", "state only"), ("amr", "AMR only"), ("amr3", "AMR ±3 %"), ("j2", "J2 only"), ("noj2", "no J2")]
    for i, (key, lab) in enumerate(cases):
        e2 = TT[key + "_event"]; left_ = 0
        for nm in ("earth reentry", "escape", "moon impact"):
            f = 100 * np.mean(e2 == nm)
            ax.barh(i, f, left=left_, color=OC[nm], alpha=0.8, height=0.62)
            if f > 6:
                ax.text(left_ + f / 2, i, f"{f:.0f}", ha="center", va="center", fontsize=7.5, color="#101418")
            left_ += f
    ax.set_yticks(range(len(cases))); ax.set_yticklabels([c[1] for c in cases], fontsize=8); ax.invert_yaxis()
    ax.set_xlim(0, 100); ax.set_xlabel("share after 100 years [%]"); ax.grid(False)
    ax.set_title("how the shares depend on the run", color=S.FGDIM, fontsize=9.2)
    C.credit(fig)
    C.save_fig(fig, "plots/05_fate_2026_2126.png")


def fig6():
    E, te = ensemble()
    Np = np.load("data/nominal_pred.npz", allow_pickle=True)
    tab = E["tab"]; jd = E["jd"]; jd0 = float(E["jd0"])
    n = len(jd)
    fig = plt.figure(figsize=(16, 9.4))
    C.header(fig, f"{TITLE} · how far ahead the orbit can be predicted",
             "305 ensemble orbits from the Nov–Dec 2026 fit · spread of the apogee times and of the closest Moon passes", "")
    gs = fig.add_gridspec(3, 1, left=0.06, right=0.985, top=0.9, bottom=0.075, hspace=0.14)
    X0, X1 = 2027.0, 2031.0
    # spread of the time of the n-th apogee
    K = 150
    sig = np.full(K, np.nan); tm = np.full(K, np.nan); sig_s = np.full(K, np.nan)
    mc = np.arange(5, n)
    amr = E["amr"]; near = mc[np.abs(amr[mc] / amr[0] - 1) < 0.03]
    for k in range(K):
        v = jd[mc, k]; ok = np.isfinite(v)
        if ok.sum() > 0.9 * len(mc):
            lo, hi = np.percentile(v[ok], [16, 84]); sig[k] = (hi - lo) / 2 * 1440; tm[k] = T_PRED + (np.median(v[ok]) - jd0) / 365.25
        v = jd[near, k]; ok = np.isfinite(v)
        if ok.sum() > 0.9 * len(near):
            lo, hi = np.percentile(v[ok], [16, 84]); sig_s[k] = (hi - lo) / 2 * 1440
    ax = fig.add_subplot(gs[0])
    ax.plot(tm, sig, color="#ff8a80", lw=1.2, label="all Monte-Carlo orbits (AMR ±10 %)")
    ax.plot(tm, sig_s, color="#fff59d", lw=1.2, label="orbits with AMR within 3 % of the fit")
    d = Np["d_check"]; tc = T_PRED + (Np["jd_check"] - jd0) / 365.25
    ax.set_yscale("log"); ax.set_ylim(0.01, 3e4); ax.set_xlim(X0, X1); ax.tick_params(labelbottom=False)
    ax.set_ylabel("1σ of the apogee time [min]")
    a2 = ax.twinx(); a2.grid(False); a2.plot(tc, np.maximum(d, 1e-2), color="#4fc3f7", lw=1.0, ls="--")
    a2.set_yscale("log"); a2.set_ylim(0.01, 3e6); a2.set_ylabel("compiled − precise model [km]", color="#4fc3f7")
    ax.plot([], [], color="#4fc3f7", lw=1.0, ls="--", label="same start, two force-model codes (right axis)")
    ax.legend(fontsize=7.6, loc="upper left")

    ax = fig.add_subplot(gs[1])
    for k in range(5, n, 2):
        m = np.isfinite(tab[k, :, 8]) & (te[k] < X1)
        ax.plot(te[k][m], tab[k, m, 8] / 1e3, ".", color=(1, 0.54, 0.5, 0.25), ms=2)
    m = np.isfinite(tab[0, :, 8]) & (te[0] < X1)
    ax.plot(te[0][m], tab[0, m, 8] / 1e3, "o", color="#ffffff", ms=3, label="nominal")
    ax.axhline(61.5, color=(1, 1, 1, 0.35), ls=":", lw=0.7); S.label(ax, X0 + 0.03, 66, "Hill sphere of the Moon", size=7.2, color=S.FGDIM)
    ax.set_ylim(0, 260); ax.set_xlim(X0, X1); ax.set_ylabel("closest Moon distance\neach revolution [10³ km]"); ax.tick_params(labelbottom=False)
    ax.legend(fontsize=7.6, loc="upper right")

    ax = fig.add_subplot(gs[2])
    for k in range(5, n, 2):
        m = np.isfinite(tab[k, :, 7]) & (te[k] < X1)
        ax.plot(te[k][m], tab[k, m, 7] / 1e3, color=(1, 0.54, 0.5, 0.16), lw=0.5)
    m = np.isfinite(tab[0, :, 7]) & (te[0] < X1)
    ax.plot(te[0][m], tab[0, m, 7] / 1e3, color="#ffffff", lw=1.0, label="nominal")
    ax.axhline(6.498, color=S.DANGER, lw=0.6, ls=":"); S.label(ax, X0 + 0.03, 6.9, "re-entry", color=S.DANGER, size=7)
    ax.set_yscale("log"); ax.set_ylim(5.5, 120); ax.set_yticks([6, 10, 20, 40, 80]); ax.set_yticklabels(["6", "10", "20", "40", "80"])
    ax.set_xlim(X0, X1); ax.set_xlabel("year"); ax.set_ylabel("perigee radius [10³ km]"); ax.legend(fontsize=7.6, loc="upper right")
    C.credit(fig)
    C.save_fig(fig, "plots/06_predictability_2027_2031.png")


if __name__ == "__main__":
    which = sys.argv[1:] or ["1", "2", "3", "4", "5", "6"]
    for w in which:
        globals()["fig" + w]()
