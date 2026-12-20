"""Shared helpers: rotating frame, plotting style (SatObserver-MX dark palette, Menlo, credit), figure saving.
The style and save functions are those of ~/ciscluar/Change3/src/common.py."""
import numpy as np
import dyn

P_MOON = 27.321661
P_RES = P_MOON / 3            # 9.1072 d
P_ZONE = (7.9, 10.6)          # period band of the 3:1 zone used for the residence statistics, d


def rotating(jd, r):
    """Earth-Moon synodic frame, x to the Moon, z along the lunar orbit normal; km (not scaled)."""
    rm, vm = dyn.moon_geo(jd)
    rm, vm = rm.T, vm.T
    xh = rm / np.linalg.norm(rm, axis=1)[:, None]
    zh = np.cross(rm, vm); zh /= np.linalg.norm(zh, axis=1)[:, None]
    yh = np.cross(zh, xh)
    R = np.stack([xh, yh, zh], 1)
    return np.einsum("nij,nj->ni", R, r), rm


def year(jd):
    from astropy.time import Time
    return Time(np.asarray(jd), format="jd", scale="tt").decimalyear


def utc(jd, n=16):
    from astropy.time import Time
    return Time(jd, format="jd", scale="tt").utc.iso[:n]


# ---------- style (SatObserver-MX dark palette, Menlo, HUD, credit) ----------
def style():
    import sys
    sys.path.insert(0, "/Users/mickey/sda/starship-ITF-14/work")
    import ift14_style as S
    import matplotlib.pyplot as plt
    plt.rcParams.update({"axes.facecolor": "#05070a", "figure.facecolor": S.BG, "axes.edgecolor": "#2a323c",
                         "axes.labelcolor": S.FGDIM, "xtick.color": S.FGDIM, "ytick.color": S.FGDIM,
                         "text.color": S.FG, "axes.titlecolor": S.FG, "grid.color": (1, 1, 1, 0.08),
                         "legend.facecolor": (0.04, 0.05, 0.07, 0.85), "legend.edgecolor": "#2a323c",
                         "legend.labelcolor": S.FG, "savefig.facecolor": S.BG, "axes.grid": True})
    return S


def header(fig, title, subtitle, right=""):
    S = style()
    fig.text(0.012, 0.975, title, color="#cfd6dd", fontsize=13, fontweight="bold", va="center")
    fig.text(0.012, 0.950, subtitle, color=S.FGDIM, fontsize=10.5, va="center")
    if right:
        fig.text(0.988, 0.975, right, color=S.FG, fontsize=11, va="center", ha="right")


def credit(fig, extra="", data="MPC / NEOCP astrometry, Bill Gray / Project Pluto TLEs, JPL DE440"):
    S = style()
    fig.text(0.988, 0.008, ((f"Data: {data}   ·   " if data else "")
                            + (extra + "   ·   " if extra else "") + "Illustration: Mickey"),
             color=S.FG, fontsize=9.5, ha="right", va="bottom", path_effects=[S.HALO])


# ---------- saving: long side fixed in pixels, credit below everything, padded tight bbox ----------
LONG_PX = 3960
PAD_IN = 0.22
CREDIT_GAP_IN = 0.30          # vertical gap between the lowest axis artist and the credit line


def place_credit(fig):
    """Move the credit text so its top sits CREDIT_GAP_IN below the lowest axes artist
    (tick labels, axis labels, colourbars), right-aligned with the rightmost axes."""
    cred = [t for t in fig.texts if "Illustration: Mickey" in t.get_text()]
    if not cred or not fig.axes:
        return
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    bbs = [ax.get_tightbbox(r) for ax in fig.axes if ax.get_visible()]
    bbs = [b for b in bbs if b is not None]
    H, W = fig.bbox.height, fig.bbox.width
    y0 = min(b.y0 for b in bbs) / H
    x1 = min(max(b.x1 for b in bbs) / W, 0.995)
    for t in cred:
        t.set_position((x1, y0 - CREDIT_GAP_IN / fig.get_figheight()))
        t.set_va("top"); t.set_ha("right")


def save_fig(fig, path, long_px=LONG_PX, pad=PAD_IN):
    import matplotlib.pyplot as plt
    from PIL import Image
    place_credit(fig)
    fig.canvas.draw()
    bb = fig.get_tightbbox(fig.canvas.get_renderer())          # inches
    L = max(bb.width, bb.height) + 2 * pad
    dpi = long_px / L
    for _ in range(5):
        fig.savefig(path, dpi=dpi, bbox_inches="tight", pad_inches=pad)
        got = max(Image.open(path).size)
        if got == long_px:
            break
        dpi *= long_px / got
    plt.close(fig)
    im = Image.open(path)
    w, h = im.size
    if max(w, h) != long_px:          # last resort: adjust the outer padding by a few pixels
        d = long_px - max(w, h)
        bg = im.getpixel((1, 1))
        if w >= h:
            new = Image.new(im.mode, (long_px, h), bg)
            new.paste(im.crop((max(0, -d) // 2, 0, max(0, -d) // 2 + min(w, long_px), h)), (max(0, d) // 2, 0))
        else:
            new = Image.new(im.mode, (w, long_px), bg)
            new.paste(im.crop((0, max(0, -d) // 2, w, max(0, -d) // 2 + min(h, long_px))), (0, max(0, d) // 2))
        new.save(path)
    w, h = Image.open(path).size
    print(f"wrote {path}  {w}x{h}")
