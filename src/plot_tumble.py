"""Tumbling figures 07-09.  Needs src/fit_tumble.py periods | spin | wobble.

  src/plot_tumble.py [7 8 9]
"""
import sys, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import common as C, tumble as TB, fit_tumble as FT

S = C.style()
TITLE = "Spektr-R (RadioAstron) 2011-037A"
SUB = "P13 Baihuashan · RASA 11 + QHY268M · Lum · 480 × 20 s · 2026-12-19 17:05 → 19:55 UTC"
FL = "#ffd54f"


def mag_of(flux, D):
    d = np.median(D["dist"]) * 1e3
    return TB.MAG_SUN - 2.5 * np.log10(np.maximum(flux, 1e-6) / (math.pi * d * d))


def fig7():
    D = TB.load_photometry()
    L = np.load("data/lc_periods.npz")
    P1, P2 = float(L["P1"]), float(L["P2"])
    mask = L["mask"]; fl = L["flashes"]; rf = L["resid_flux"]
    t, F, e, good = D["t"], D["flux"], D["err"], D["good"]
    fig = plt.figure(figsize=(16, 10.4))
    C.header(fig, f"{TITLE} · light curve of 2026-12-19", SUB + f" · range {np.median(D['dist']):,.0f} km · phase angle {np.median(D['phase']):.1f}°", "")
    gs = fig.add_gridspec(3, 3, left=0.055, right=0.985, top=0.9, bottom=0.07, hspace=0.3, wspace=0.22, height_ratios=[0.85, 1.25, 1.0])

    ax = fig.add_subplot(gs[0, :])
    ax.plot(t[good] / 60, D["mag"][good], "-", color=(1, 1, 1, 0.18), lw=0.4)
    ax.plot(t[mask] / 60, D["mag"][mask], ".", color=S.ACCENT, ms=3.5, label="smooth curve (369)")
    ax.plot(t[fl] / 60, D["mag"][fl], "o", color=FL, ms=4, label=f"flashes ({len(fl)})")
    bad = ~good
    ax.plot(t[bad] / 60, D["mag"][bad], "x", color=S.FGDIM, ms=3, label="blended or low S/N (51)")
    ax.invert_yaxis(); ax.set_xlim(-1, 171); ax.set_xlabel("minutes from 17:04:59 UTC"); ax.set_ylabel("magnitude (Gaia G zero point)")
    ax.legend(fontsize=7.6, loc="lower right", ncol=3)

    # folded
    ax = fig.add_subplot(gs[1, :2])
    ph = (t / P1) % 1
    sc = ax.scatter(ph[mask], D["mag"][mask], c=t[mask] / 60, s=9, cmap="viridis", zorder=4)
    ax.scatter(ph[fl], D["mag"][fl], s=26, facecolors="none", edgecolors=FL, lw=1.0, zorder=5, label="flashes")
    _, c, _ = FT.fourier_fit(t[mask], F[mask], e[mask], P1, 6)
    pp = np.linspace(0, 1, 500)
    A = FT.fourier_design(pp * P1, P1, 6)
    ax.plot(pp, mag_of(A @ c, D), color="#ff8a80", lw=1.0, label="Fourier series (order 6) as seen through 20 s exposures")
    # the same series without the exposure smearing
    cols = [np.ones_like(pp)]
    for k in range(1, 7):
        w = 2 * np.pi * k * pp
        cols += [np.cos(w), np.sin(w)]
    c4 = FT.fourier_fit(t[mask], F[mask], e[mask], P1, 4)[1]            # order 4: higher terms are not recoverable through 20 s
    un = np.column_stack(cols[:9]) @ c4
    ax.plot(pp, mag_of(np.where(un > 0.3, un, np.nan), D), color="#ffffff", lw=0.8, ls="--", label="order 4 with the smearing removed")
    ax.set_ylim(17.4, 13.2); ax.set_xlim(0, 1); ax.set_xlabel(f"rotation phase,  P₁ = {P1:.3f} ± {float(L['P1e']):.3f} s"); ax.set_ylabel("magnitude")
    ax.legend(fontsize=7.6, loc="upper right")
    cb = fig.colorbar(sc, ax=ax, pad=0.01); cb.set_label("minutes", fontsize=8); cb.ax.tick_params(labelsize=7.5)

    # flash diagram: rotation phase against wobble phase
    ax = fig.add_subplot(gs[1, 2])
    w = (t / P2) % 1
    ax.scatter(w[mask], ph[mask], s=4, color=(1, 1, 1, 0.22))
    s2 = ax.scatter(w[fl], ph[fl], c=np.log10(np.maximum(rf[fl], 0.05)), s=28, cmap="autumn_r", zorder=5, edgecolors="none")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xlabel(f"wobble phase,  P₂ = {P2:.1f} ± {float(L['P2e']):.1f} s"); ax.set_ylabel("rotation phase")
    cb = fig.colorbar(s2, ax=ax, pad=0.02); cb.set_label("log₁₀ excess [m²]", fontsize=8); cb.ax.tick_params(labelsize=7.5)
    ax.set_title("where the flashes fall", color=S.FGDIM, fontsize=9.2)

    # periodograms
    from astropy.timeseries import LombScargle
    f = np.linspace(1 / 5000, 1 / 42.0, 30000)
    fs = 1 / np.median(np.diff(t)[np.diff(t) < 30])
    ax = fig.add_subplot(gs[2, 0])
    p = LombScargle(t[good], D["mag"][good], D["mag_err"][good]).power(f)
    ax.plot(f * 1e3, p, color=S.ACCENT, lw=0.8)
    for k, lab in ((1, "f₁"), (2, "2f₁"), (3, "3f₁"), (4, "4f₁")):
        fk = k / P1
        fa = fk if fk < fs / 2 else fs - fk
        ax.axvline(fa * 1e3, color=FL, lw=0.6, ls=":")
        S.label(ax, fa * 1e3, 0.62 - 0.07 * k, lab + ("" if fk < fs / 2 else " alias"), size=7, ha="center", color=FL)
    ax.set_xlabel("frequency [mHz]"); ax.set_ylabel("Lomb–Scargle power"); ax.set_title("all good points", color=S.FGDIM, fontsize=9.2)
    ax.set_xlim(0, fs / 2 * 1e3)

    ax = fig.add_subplot(gs[2, 1])
    _, c6, _ = FT.fourier_fit(t[mask], F[mask], e[mask], P1, 6)
    res = F - FT.fourier_design(t, P1, 6) @ c6
    p = LombScargle(t[mask], res[mask], e[mask]).power(f)
    ax.plot(f * 1e3, p, color="#80cbc4", lw=0.8)
    f1, f2 = 1 / P1, 1 / P2
    for k in (0, 1, 2):
        for j in (-2, -1, 1, 2):
            fk = k * f1 + j * f2
            if 0 < fk < fs / 2:
                ax.axvline(fk * 1e3, color=FL, lw=0.5, ls=":")
    ax.set_xlabel("frequency [mHz]"); ax.set_title("smooth curve minus the P₁ series · dotted: k·f₁ ± j·f₂", color=S.FGDIM, fontsize=9.2)
    ax.set_xlim(0, fs / 2 * 1e3)

    ax = fig.add_subplot(gs[2, 2])
    ax.plot(L["P2s"], L["c2w"], color="#80cbc4", lw=1.0)
    ax.axvline(P2, color=FL, lw=0.7, ls=":")
    ax.set_xlabel("trial P₂ [s]"); ax.set_ylabel("χ² of the two-period series"); ax.set_title("second period from the smooth curve", color=S.FGDIM, fontsize=9.2)
    C.credit(fig, data="")
    C.save_fig(fig, "plots/07_lightcurve_2026-12-19.png")




# ---------------------------------------------------------------- body mesh and a painter's renderer (as the HTML viewer)
def mesh(delta):
    f, R = TB.F_DISH, TB.R_DISH
    Q = []
    pt = lambda r, ph: np.array([r * r / (4 * f), r * math.cos(ph), r * math.sin(ph)])
    NR, NS = 8, 36
    for i in range(NR):
        r0, r1 = R * i / NR, R * (i + 1) / NR
        for k in range(NS):
            a, b = 2 * math.pi * k / NS, 2 * math.pi * (k + 1) / NS
            Q.append((np.array([pt(r0, a), pt(r1, a), pt(r1, b), pt(r0, b)]), "mirror" if r1 <= TB.R_MIRROR + 1e-6 else "dish"))   # normal to +X

    def prism(rad, x0, x1, ns, rot):
        ring = lambda x: [np.array([x, rad * math.cos(2 * math.pi * (k + rot) / ns), rad * math.sin(2 * math.pi * (k + rot) / ns)]) for k in range(ns)]
        a, b = ring(x0), ring(x1)
        for k in range(ns):
            j = (k + 1) % ns
            Q.append((np.array([a[k], b[k], b[j], a[j]]), "bus"))
        Q.append((np.array(a[::-1]), "bus")); Q.append((np.array(b), "bus"))
    prism(TB.BUS_R, TB.BUS_X0, TB.BUS_X1, 6, 0.0)
    prism(TB.FOC_R, TB.FOC_X0, TB.FOC_X1, 8, 0.5)
    d = math.radians(delta)
    n = np.array([math.cos(d), 0, math.sin(d)]); t = np.array([-math.sin(d), 0, math.cos(d)])
    for sy in (1, -1):
        for k in range(6):
            y0 = sy * (TB.PAN_Y0 + (TB.PAN_Y1 - TB.PAN_Y0) * k / 6); y1 = sy * (TB.PAN_Y0 + (TB.PAN_Y1 - TB.PAN_Y0) * (k + 1) / 6)
            c0, c1 = np.array([TB.PAN_X, y0, 0.0]), np.array([TB.PAN_X, y1, 0.0]); w = TB.PAN_W / 2
            p = np.array([c0 - w * t, c0 + w * t, c1 + w * t, c1 - w * t])
            if np.cross(p[1] - p[0], p[3] - p[0]) @ n < 0:
                p = p[[0, 3, 2, 1]]
            Q.append((p, "panel"))
    return Q


MATS = {"dish": ((150, 160, 172), (214, 186, 120)), "mirror": ((205, 214, 226), (214, 186, 120)),
        "bus": ((176, 152, 104), (176, 152, 104)), "panel": ((70, 110, 190), (150, 150, 150))}


def camera(l):
    """Rows: screen x (east to the left), y (north up), depth; l = unit vector from the object to the camera."""
    east = np.cross([0, 0, 1.0], -l); east /= np.linalg.norm(east)
    north = np.cross(-l, east)
    return np.array([-east, north, l])


def render(ax, R, Cm, S0, Q, lim=7.4, arrows=()):
    from matplotlib.patches import Polygon
    M = Cm @ R
    sb = R.T @ S0; cam = R.T @ Cm[2]
    items = []
    for p, kind in Q:
        n = np.cross(p[1] - p[0], p[-1] - p[0]); n /= np.linalg.norm(n)
        pp = (p - np.array([1.2, 0, 0])) @ M.T
        facing = n @ cam > 0
        nn = n if facing else -n
        lit = max(0.0, nn @ sb)
        col = np.array(MATS[kind][0 if facing else 1]) * (0.10 + 0.90 * lit) / 255.0
        items.append((pp[:, 2].mean(), pp[:, :2], col))
    for z, xy, col in sorted(items, key=lambda it: it[0]):
        ax.add_patch(Polygon(xy, closed=True, facecolor=np.clip(col, 0, 1), edgecolor=(0, 0, 0, 0.25), lw=0.2))
    for v, col, lab in arrows:
        u = Cm @ v
        ax.plot([0, 6.4 * u[0]], [0, 6.4 * u[1]], color=col, lw=0.9, ls="--" if lab.startswith("L") else "-")
        ax.text(6.7 * u[0], 6.7 * u[1], lab, color=col, fontsize=6.5, ha="center", va="center")
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.grid(False)


def final():
    Z = np.load("data/tumble_final.npz", allow_pickle=True)
    return Z["par"].item(), Z


def fig8():
    par, Z = final()
    D = TB.load_photometry()
    per = np.load("data/lc_periods.npz")
    P1, P2 = float(per["P1"]), float(per["P2"]); mask = per["mask"]; fl = per["flashes"]
    M = FT.Model(D, mask)
    c2, alb, mod = M.solve(par)
    t = D["t"]; ph = (t / P1) % 1
    fig = plt.figure(figsize=(16, 11.0))
    C.header(fig, f"{TITLE} · 3D tumbling model against the light curve", SUB + f" · {str(Z['label'])}", "")
    gs = fig.add_gridspec(3, 6, left=0.055, right=0.985, top=0.905, bottom=0.05, hspace=0.3, wspace=0.5, height_ratios=[1.25, 1.0, 0.95])
    # folded data and model
    ax = fig.add_subplot(gs[0, :4])
    ax.scatter(ph[mask], mag_of(D["flux"][mask], D), s=10, color=S.ACCENT, label="observed, smooth curve", zorder=4)
    ax.scatter(ph[fl], mag_of(D["flux"][fl], D), s=14, facecolors="none", edgecolors=FL, lw=0.8, label="observed, flashes (not fitted)", zorder=3)
    ax.scatter(ph[mask], mag_of(mod, D), s=5, color="#ff8a80", label="model through the 20 s exposures", zorder=5)
    ax.set_ylim(17.2, 13.2); ax.set_xlim(0, 1); ax.set_xlabel(f"rotation phase (P₁ = {P1:.3f} s)"); ax.set_ylabel("magnitude")
    ax.legend(fontsize=7.6, loc="upper right")
    S.label(ax, 0.02, 0.06, f"χ² = {c2:.0f} for {mask.sum()} points · rms {np.std(mag_of(D['flux'][mask], D) - mag_of(mod, D)):.3f} mag", size=7.8, transform=ax.transAxes)
    # components over one rotation, unsmeared
    ax = fig.add_subplot(gs[0, 4:])
    k0 = np.argmin(abs(t - 0.5 * t[-1])); tt = t[k0] - ((t[k0] / P1) % 1) * P1 + np.linspace(0, P1, 400)
    Sg = np.tile(D["S"][k0], (400, 1)); Og = np.tile(D["O"][k0], (400, 1))
    R = FT.attitude(par, tt)[0]
    M.set_delta(par.get("delta", 0.0))
    comp = TB.components(R, Sg, Og, *M.body) * alb
    cols = ["#cfd6dd", "#d6ba78", "#b09868", "#4678be", "#969696"]
    for k in range(TB.NCOMP):
        if comp[:, k].max() > 0.02:
            ax.plot(np.linspace(0, 1, 400), comp[:, k], color=cols[k], lw=1.1, label=f"{TB.COMP[k]} (albedo {alb[k]:.2f})")
    ax.plot(np.linspace(0, 1, 400), comp.sum(1), color="#ff8a80", lw=0.8, ls="--", label="sum")
    ax.set_xlim(0, 1); ax.set_xlabel("rotation phase"); ax.set_ylabel("reflecting area ρ·A·cos i·cos e / π·π [m²]")
    ax.set_ylabel("effective area [m²]"); ax.legend(fontsize=7, loc="upper right"); ax.set_title("what is seen when (no exposure smearing)", color=S.FGDIM, fontsize=9.2)
    # time domain: ten rotations
    ax = fig.add_subplot(gs[1, :])
    a, b = 0.42 * t[-1], 0.42 * t[-1] + 10.5 * P1
    tg = np.arange(a, b, 0.5)
    Sg = np.array([np.interp(tg, t, D["S"][:, k]) for k in range(3)]).T; Og = np.array([np.interp(tg, t, D["O"][:, k]) for k in range(3)]).T
    fg, _ = M.full_curve(par, alb, tg, Sg, Og)
    ax.plot(tg / 60, mag_of(fg, D), color="#ff8a80", lw=0.9, label="model, unsmeared")
    Mall = FT.Model(D, D["good"]); fa = Mall.basis(par) @ alb
    w = (t >= a) & (t <= b)
    g = D["good"]
    ax.errorbar(t[w & mask] / 60, D["mag"][w & mask], xerr=10 / 60, fmt="o", color=S.ACCENT, ms=3.5, lw=0.7, label="observed (bar = exposure)")
    ax.errorbar(t[w & g & ~mask] / 60, D["mag"][w & g & ~mask], xerr=10 / 60, fmt="o", color=FL, ms=3.5, lw=0.7, label="observed flash")
    ax.plot(t[g][w[g]] / 60, mag_of(fa[w[g]], D), "o", mfc="none", mec="#ffffff", ms=6, lw=0.8, label="model through the exposure")
    ax.set_ylim(17.4, 13.0); ax.set_xlim(a / 60, b / 60); ax.set_xlabel("minutes from 17:04:59 UTC"); ax.set_ylabel("magnitude")
    ax.legend(fontsize=7.4, loc="upper right", ncol=4)
    # renders over one rotation
    Q = mesh(par.get("delta", 0.0))
    S0 = D["S"][k0]; O0 = D["O"][k0]; Cm = camera(O0); Lin = TB.unit(par["ra"], par["dec"])
    t0 = t[k0] - ((t[k0] / P1) % 1) * P1
    for j in range(6):
        ax = fig.add_subplot(gs[2, j])
        tj = t0 + j / 6 * P1
        Rj = FT.attitude(par, np.array([tj]))[0][0]
        render(ax, Rj, Cm, S0, Q, arrows=((S0, S.SUN, "Sun"), (Lin, "#ff8a80", "L")))
        ax.set_title(f"phase {j / 6:.2f}", color=S.FGDIM, fontsize=8.8)
    fig.text(0.055, 0.03, "bottom row: the model as seen from P13 (north up, east left), lit by the Sun · grey: dish front, tan: back · L = angular momentum", color=S.FGDIM, fontsize=8.5)
    C.credit(fig, data="")
    C.save_fig(fig, "plots/08_tumbling_model.png")


def fig9():
    par, Z = final()
    D = TB.load_photometry()
    per = np.load("data/lc_periods.npz")
    P1, P2 = float(per["P1"]), float(per["P2"])
    sol = Z["solutions"]                   # rows: ra, dec, chi2, kind (0 spin, 1 wobble), flash score
    fig = plt.figure(figsize=(16, 9.6))
    C.header(fig, f"{TITLE} · angular momentum direction and the flashes", SUB, "")
    gs = fig.add_gridspec(2, 3, left=0.05, right=0.985, top=0.9, bottom=0.075, hspace=0.28, wspace=0.22)
    ax = fig.add_subplot(gs[0, :2], projection="mollweide")
    ax.set_facecolor("#05070a"); ax.grid(True, color=(1, 1, 1, 0.12))
    X = lambda ra: -np.radians((np.asarray(ra) + 180) % 360 - 180)            # RA increasing to the left
    sc = ax.scatter(X(sol[:, 0]), np.radians(sol[:, 1]), c=sol[:, 2], s=np.where(sol[:, 3] > 0, 90, 34), cmap="viridis_r",
                    marker="o", edgecolors="#ffffff", linewidths=np.where(sol[:, 3] > 0, 0.9, 0.2), zorder=5)
    ax.scatter(X((sol[:, 0] + 180) % 360), np.radians(-sol[:, 1]), c=sol[:, 2], s=18, cmap="viridis_r", marker="x", zorder=4)
    S0 = D["S"].mean(0); O0 = D["O"].mean(0); H = S0 + O0; H /= np.linalg.norm(H)
    for v, col, lab in ((S0, S.SUN, "Sun"), (O0, S.ACCENT, "P13"), (H, "#ffffff", "bisector")):
        ra = np.degrees(np.arctan2(v[1], v[0])) % 360; de = np.degrees(np.arcsin(v[2] / np.linalg.norm(v)))
        ax.plot(X(ra), np.radians(de), "*", color=col, ms=11, zorder=6)
        ax.text(X(ra), np.radians(de) + 0.11, lab, color=col, fontsize=7.5, ha="center")
    # great circle 90 deg from the bisector
    Fh = TB.frame_from_axis(H); u = np.linspace(0, 2 * np.pi, 361)
    gc = np.outer(np.cos(u), Fh[:, 0]) + np.outer(np.sin(u), Fh[:, 1])
    xr = X(np.degrees(np.arctan2(gc[:, 1], gc[:, 0])) % 360); yd = np.arcsin(gc[:, 2])
    brk = np.where(np.abs(np.diff(xr)) > 1.0)[0] + 1
    for seg in np.split(np.arange(len(u)), brk):
        ax.plot(xr[seg], yd[seg], color=(1, 1, 1, 0.35), lw=0.8, ls="--")
    ax.plot(X(par["ra"]), np.radians(par["dec"]), "o", mfc="none", mec="#ff8a80", ms=17, mew=1.6, zorder=7)
    ax.set_xticklabels(["10h", "8h", "6h", "4h", "2h", "0h", "22h", "20h", "18h", "16h", "14h"], fontsize=7, color=S.FGDIM)
    ax.tick_params(labelsize=7)
    cb = fig.colorbar(sc, ax=ax, pad=0.02, shrink=0.8); cb.set_label("χ² of the smooth curve", fontsize=8); cb.ax.tick_params(labelsize=7.5)
    ax.set_title("angular momentum direction (RA, Dec) of every solution found · large: with wobble · crosses: the opposite direction\n"
                 "dashed: 90° from the Sun–observer bisector · red ring: the solution of plot 08 and tumbling_3d.html", color=S.FGDIM, fontsize=8.8)

    # nutation and the flash test
    G = FT.flash_groups(D, per)
    ax = fig.add_subplot(gs[0, 2])
    tt = np.arange(0, 2 * P2, 1.0)
    R, B, w0, I = FT.attitude(par, tt)
    Lin = TB.unit(par["ra"], par["dec"])
    e3 = B[:, 2]
    nut = np.degrees(np.arccos(np.clip(np.einsum("tij,j->ti", R, e3) @ Lin, -1, 1)))
    xax = np.degrees(np.arccos(np.clip(np.einsum("tij,j->ti", R, np.array([1.0, 0, 0])) @ Lin, -1, 1)))
    ax.plot(tt / 60, nut, color="#ff8a80", lw=1.1, label="turning axis of the body ∧ angular momentum")
    ax.plot(tt / 60, xax - 90, color="#a5d6a7", lw=0.8, label="dish axis ∧ angular momentum, minus 90°")
    ax.set_xlabel("minutes"); ax.set_ylabel("angle [deg]"); ax.legend(fontsize=7.2, loc="upper right")
    ax.set_title(f"the wobble over two periods P₂ = {P2:.0f} s", color=S.FGDIM, fontsize=9.2)

    for j, nm in enumerate(("A", "B", "C")):
        ax = fig.add_subplot(gs[1, j])
        fi, qi = G[nm]
        if len(fi) < 3:
            ax.set_axis_off(); continue
        pf = FT.bisector_paths(par, D, fi); pq = FT.bisector_paths(par, D, qi)
        n, hf, hn, hit = FT.flash_normal(pf, pq)
        Fr = TB.frame_from_axis(n)
        proj = lambda p: (np.degrees(p @ Fr[:, 0]), np.degrees(p @ Fr[:, 1]))
        for p in pq:
            x, y = proj(p); ax.plot(x, y, color=(1, 1, 1, 0.18), lw=0.6)
        for p, h in zip(pf, hit):
            x, y = proj(p); ax.plot(x, y, color=FL if h else "#ff8a80", lw=1.1)
        ax.add_patch(plt.Circle((0, 0), 1.5, fill=False, ec="#ffffff", lw=0.8, ls=":"))
        ax.set_xlim(-14, 14); ax.set_ylim(-14, 14); ax.set_aspect("equal")
        ax.set_xlabel("deg"); ax.set_ylabel("deg")
        ang = np.degrees(np.arccos(np.clip(n, -1, 1)))
        ax.set_title(f"flash group {nm} · circle (1.5°) crossed by {hf}/{len(fi)} flash\nand {hn}/{len(qi)} quiet exposures · "
                     f"{ang[0]:.0f}° / {ang[1]:.0f}° / {ang[2]:.0f}° from +X / +Y / +Z", color=S.FGDIM, fontsize=8.2)
    C.credit(fig, data="")
    C.save_fig(fig, "plots/09_pole_and_flashes.png")


if __name__ == "__main__":
    for w in (sys.argv[1:] or ["7", "8", "9"]):
        globals()["fig" + w]()
