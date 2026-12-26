"""Figures 10-13 of the two-night inversion.  Needs data/posterior_*.npz.   src/plot_inversion.py [10 11 12 13]"""
import math, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, corner
import common as C, tumble as TB, photomodel as PM, posterior as Q, results as RS

S = C.style(); TITLE = "Spektr-R (RadioAstron) 2011-037A"; COL = {"A": "#4fc3f7", "B": "#ce93d8", "C": "#ff8a80", "D": "#ffd54f", "E": "#a5d6a7"}; MCOL = ["#cfd6dd", "#ffffff", "#d6a24a", "#8d6e3f", "#b58a4a", "#4678be", "#9e9e9e", "#80deea", "#ce93d8", "#f48fb1", "#80cbc4"]
NIGHT = {1: ("2026-12-19", 107.803, 53.6), 2: ("2026-12-25", 106.963, 38.7)}


def get(m): P = Q.Problem(m); z = np.load(f"data/posterior_{m}.npz"); return P, z, *RS.best(P, z)


def fig10(m="A", other="C"):
    P, z, v, x = get(m); Po, _, vo, xo = get(other); s = np.exp(np.median(z["samples"][:, -2:], 0)); L = np.load("data/lc_periods.npz"); fig = plt.figure(figsize=(16, 11)); C.header(fig, f"{TITLE} · light curves and model", f"2026-12-19 (20 s exposures) and 2026-12-25 (8 s) · {RS.LABEL[m]}")
    gs = fig.add_gridspec(4, 2, left=.055, right=.985, top=.905, bottom=.06, hspace=.36, wspace=.13, height_ratios=[1.35, .45, 1.0, 1.0])
    for k in (1, 2):
        n = np.load(f"data/lc_night{k}.npz"); d0, Pk, ph0 = NIGHT[k]; use = n["mask"] if k == 1 else n["good"]; t = n["t"]; f = (t / Pk) % 1; mg = RS.to_mag(n["flux"], n["dist"]); er = 1.086 * n["err"] / np.maximum(n["flux"], 1e-3); fit = RS.curve(P, v, x, k, t, 8 if k == 1 else 4, float(n["texp"])); mf = RS.to_mag(fit, n["dist"])
        ax = fig.add_subplot(gs[0, k - 1]); ax.errorbar(f[use], mg[use], er[use], fmt="o", ms=2.6, lw=.5, color=S.ACCENT, label="observed"); fo = RS.to_mag(RS.curve(Po, vo, xo, k, t, 8 if k == 1 else 4, float(n["texp"])), n["dist"]); ax.plot(f[use], fo[use], ".", ms=1.8, color="#ffffff", label="model, " + RS.LABEL[other], zorder=4); ax.plot(f[use], mf[use], ".", ms=3.2, color="#ff8a80", label="model, " + RS.LABEL[m], zorder=5)
        if k == 1: ax.plot(f[L["flashes"]], mg[L["flashes"]], "o", mfc="none", mec="#ffd54f", ms=4.5, lw=.7, label="flash, not fitted")
        ax.set_ylim(17.6, 12.9); ax.set_xlim(0, 1); ax.set_ylabel("magnitude"); ax.legend(fontsize=8, loc="upper right" if k == 1 else "upper left"); ax.set_title(f"{d0} · phase angle {ph0}° · turn period {Pk} s", fontsize=9.6, color=S.FGDIM)
        ax = fig.add_subplot(gs[1, k - 1]); r = (n["flux"] - fit) / np.hypot(n["err"], .03 * np.maximum(n["flux"], .5)) / s[k - 1]; ax.plot(f[use], r[use], ".", ms=3, color=S.ACCENT); ax.axhline(0, color=S.FGDIM, lw=.6); ax.set_ylim(-4.5, 4.5); ax.set_xlim(0, 1); ax.set_ylabel("residual [σ]"); ax.set_xlabel("turn phase")
        tt = np.linspace(0, Pk, 361) + 12 * Pk; ax = fig.add_subplot(gs[2, k - 1]); tot = np.zeros(361)
        for i, nm in enumerate(PM.MATERIALS + ["antenna front"]):
            y = np.zeros_like(x); idx = [30] if i == 10 else [3 * i, 3 * i + 1, 3 * i + 2]; y[idx] = x[idx]; c = RS.curve(P, v, y, k, tt); tot += c
            if c.max() > .25: ax.plot((tt - 12 * Pk) / Pk, c, color=MCOL[i], lw=1.3, label=nm)
        ax.plot((tt - 12 * Pk) / Pk, tot, color="#ff8a80", lw=.9, ls="--", label="sum"); ax.set_xlim(0, 1); ax.set_yscale("symlog", linthresh=1); ax.set_ylim(0, 30); ax.set_yticks([0, .5, 1, 3, 10, 30], ["0", "0.5", "1", "3", "10", "30"]); ax.set_ylabel("reflecting area [m²]"); ax.set_xlabel("turn phase"); ax.legend(fontsize=7, ncol=3, loc="upper left" if k == 2 else "upper right")
        ax = fig.add_subplot(gs[3, k - 1]); a = .45 * t[-1]; tg = np.arange(a, a + 6.5 * Pk, 1.0); dg = np.interp(tg, t, n["dist"]); R = z["reflectance"]; B = np.array([RS.to_mag(RS.curve(P, z["samples"][i][:-2], R[i], k, tg), dg) for i in range(40)]); lo, hi = np.percentile(B, [5, 95], 0); ax.fill_between(tg / 60, lo, hi, color="#ff8a80", alpha=.3, lw=0, label="90 % posterior"); ax.plot(tg / 60, RS.to_mag(RS.curve(P, v, x, k, tg), dg), color="#ff8a80", lw=1, label="model, no exposure blur")
        w = use & (t > a) & (t < tg[-1]); ax.errorbar(t[w] / 60, mg[w], er[w], xerr=float(n["texp"]) / 120, fmt="o", ms=3, lw=.7, color=S.ACCENT, label="observed"); ax.set_ylim(17.6, 12.9); ax.set_xlim(a / 60, tg[-1] / 60); ax.set_xlabel("minutes from the first exposure"); ax.set_ylabel("magnitude"); ax.legend(fontsize=7.4, ncol=3, loc="upper right")
    C.credit(fig, data=""); C.save_fig(fig, "plots/10_two_night_model.png")


def table(m, n=600):
    """Attitude quantities of the samples; for poles near RA 193 deg the opposite direction is used, so that the two senses of rotation overlay."""
    P, z, v, x = get(m); D = [RS.derive(P, w[:-2]) for w in z["samples"][:n]]; flip = m in "BD"; out = []
    for d in D:
        u = -d["axis"] if flip else d["axis"]; out.append([((d["ra"] + (180 if flip else 0)) + 180) % 360 - 180, -d["dec"] if flip else d["dec"], RS.ang(u, np.array([1., 0, 0])), math.degrees(math.atan2(u[2], u[1])), d["wob"], (d["P1"] - 107.8) * 1e3, d["dP"]])
    a = np.array(out); return a[np.abs(a[:, 5] - np.median(a[:, 5])) < 15]          # a few per cent of C sit in a side solution with another period


def corner_fig(sets, labels, title, sub, path):
    n = len(labels); fig = plt.figure(figsize=(1.75 * n + 1, 1.75 * n + 1)); al = np.vstack([a for a, _, _ in sets]); rng = [(min(np.percentile(a[:, j], 2.5) for a, _, _ in sets), max(np.percentile(a[:, j], 97.5) for a, _, _ in sets)) for j in range(n)]; rng = [(a - .22 * (b - a) - 1e-6, b + .22 * (b - a) + 1e-6) for a, b in rng]
    for a, c, _ in sets: corner.corner(a, fig=fig, labels=labels, range=rng, color=c, bins=28, smooth=1.0, smooth1d=.8, plot_datapoints=False, plot_density=False, fill_contours=False, levels=(.393, .865), hist_kwargs=dict(lw=1.4), contour_kwargs=dict(linewidths=1.2), label_kwargs=dict(fontsize=9), labelpad=.14)
    for ax in fig.axes: ax.tick_params(labelsize=6.8); ax.grid(False)
    ax = fig.axes
    for j in range(n):
        ax[j * n + j].set_ylim(0, 1.08 * max(np.max(l.get_ydata()) for l in ax[j * n + j].lines))          # corner scales to the last set only
        q = [np.percentile(a[:, j], [50, 16, 84]) for a, _, _ in sets]; f = lambda x: f"{x:.3g}" if abs(x) < 1000 else f"{x:.0f}"
        for i, (p, (_, c, _)) in enumerate(zip(q, sets)): ax[j * n + j].text(.5, 1.05 + .14 * (len(q) - 1 - i), f"{f(p[0])} ⁺{f(p[2] - p[0])} ₋{f(p[0] - p[1])}", transform=ax[j * n + j].transAxes, color=c, fontsize=7.4, ha="center")
    fig.subplots_adjust(top=.90, left=.085, bottom=.08, right=.985); C.header(fig, title, sub)
    for i, (_, c, l) in enumerate(sets): fig.text(.60, .86 - .024 * i, "— " + l, color=c, fontsize=10.5)
    fig.text(.60, .86 - .024 * len(sets), "contours: 39 % and 86 % of the samples (1σ, 2σ)", color=S.FGDIM, fontsize=9); C.credit(fig, data=""); C.save_fig(fig, path)


def fig11(): corner_fig([(table(m), COL[m], RS.LABEL[m] + (" (opposite direction shown)" if m in "BD" else "")) for m in "AC"], ["pole RA [°]", "pole Dec [°]", "dish axis to\nturning axis [°]", "azimuth of turning\naxis about dish [°]", "largest\nwobble [°]", "P₁ − 107.8 s\n[ms]", "P₂ − P₁ [s]"], f"{TITLE} · attitude posterior", "joint fit of 2026-12-19 and 2026-12-25", "plots/11_corner_attitude.png")


def fig12():
    def r(m):
        X = np.load(f"data/posterior_{m}.npz")["reflectance"]; g = lambda i: X[:, 3 * i + 1] + X[:, 3 * i + 2]; return np.stack([X[:, 0], g(0), X[:, 6], g(2), X[:, 21], X[:, 18], g(1)], 1)
    corner_fig([(r(m), COL[m], RS.LABEL[m]) for m in "AC"], ["dish front\ndiffuse", "dish front\nglossy", "dish back\ndiffuse", "dish back\nglossy", "white panels\ndiffuse", "wing back\ndiffuse", "gap ring\nglossy"], f"{TITLE} · reflectance posterior", "diffuse: Lambert reflectance · glossy: normal-incidence reflectance of the microfacet lobes", "plots/12_corner_reflectance.png")


def fig13():
    fig = plt.figure(figsize=(16, 9.4)); C.header(fig, f"{TITLE} · direction of the angular momentum", "posterior of each solution from the two nights, J2000"); ax = fig.add_axes([.04, .07, .92, .82], projection="mollweide"); ax.set_facecolor("#05070a"); ax.grid(True, color=(1, 1, 1, .12)); X = lambda ra: -np.radians((np.asarray(ra) + 180) % 360 - 180)
    old = np.load("data/tumble_final.npz", allow_pickle=True)["solutions"]; ax.plot(X(old[:, 0]), np.radians(old[:, 1]), "x", color=S.FGDIM, ms=6, mew=1.1, label="solutions from 12-19 alone")
    for m in "EBDAC":
        z = np.load(f"data/posterior_{m}.npz"); q = z["samples"]; ax.plot(X(q[:, 0]), np.radians(q[:, 1]), ".", color=COL[m], ms=1.6, alpha=.5); ax.plot([], [], "o", color=COL[m], ms=6, label=RS.LABEL[m])
    e = TB.ECL.T; u = np.linspace(0, 2 * np.pi, 721); g = np.stack([np.cos(u), np.sin(u), 0 * u], 1) @ e.T; x, y = X(np.degrees(np.arctan2(g[:, 1], g[:, 0]))), np.arcsin(g[:, 2]); o = np.argsort(x); ax.plot(x[o], y[o], color=S.SUN, lw=.8, alpha=.6, label="ecliptic")
    for k, ls in ((1, "--"), (2, ":")):
        n = np.load(f"data/lc_night{k}.npz"); s, b = n["S"][len(n["S"]) // 2], n["O"][len(n["O"]) // 2]; w = np.cross(s, b); w /= np.linalg.norm(w); F = TB.frame_from_axis(w); g = np.outer(np.cos(u), F[:, 0]) + np.outer(np.sin(u), F[:, 1]); x, y = X(np.degrees(np.arctan2(g[:, 1], g[:, 0]))), np.arcsin(np.clip(g[:, 2], -1, 1)); o = np.argsort(x); ax.plot(x[o], y[o], ls, color="#ce93d8", lw=1, label=f"Sun–observer plane {NIGHT[k][0][5:]}")
        h = s + b; h /= np.linalg.norm(h)
        for q, c, l in ((s, S.SUN, "Sun"), (h, "#ffffff", "bisector")): ax.plot(X(math.degrees(math.atan2(q[1], q[0]))), math.asin(q[2]), "*" if k == 1 else "P", color=c, ms=9)
    ax.set_xticklabels(["10h", "8h", "6h", "4h", "2h", "0h", "22h", "20h", "18h", "16h", "14h"], fontsize=8, color=S.FGDIM); ax.legend(fontsize=8.4, loc="lower center", ncol=4, bbox_to_anchor=(.5, -.13)); C.credit(fig, data=""); C.save_fig(fig, "plots/13_pole_posterior.png")


if __name__ == "__main__":
    for w in sys.argv[1:] or ["10", "11", "12", "13"]: globals()["fig" + w]()
