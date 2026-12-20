"""Least-squares orbit fit to astrometry with the force.py model (EGM96 8x8, Moon, Sun, Venus, Jupiter, shadowed A1/A2/A3)
or the lighter dyn2 one (Earth GM + J2, Moon, Sun, A1/A2/A3).

Parameters: 9-vector = geocentric J2000 state at JD0 (km, km/s) + A1, A2, A3 (km/s^2, Find_Orb convention).
A1 alone is a cannonball radiation pressure: AMR [m^2/kg] = A1 / 4.56e-9.
After ~/ciscluar/Change3/src/fit_2026arc.py.
"""
import numpy as np
from scipy.optimize import least_squares
import dyn2, force, obs

NPAR = 9
SCALE = np.array([1, 1, 1, 1e-6, 1e-6, 1e-6, 1e-12, 1e-12, 1e-12])
AU = dyn2.AU

# Find_Orb joint fit of 2026 Nov 10 - Dec 19 (neocpsat mpecs/Spektr-R_combined_2026_11_10.html, written 2026-12-19):
# geocentric J2000 state at epoch 2026 Dec 19.0 TT in AU and mAU/day, AMR 0.017062 +/- 0.000127 m^2/kg
FO_JD0 = 2461393.5
FO_STATE = np.concatenate([np.array([-0.001550676362, 0.001592299604, 0.000094922728]) * AU,
                           np.array([-0.093160720911, -0.239239468065, 0.125014652384]) * 1e-3 * AU / 86400.0])
FO_AMR = 0.017062


def prop(jd0, y0, jd, A, model="force"):
    """model: 'force' (EGM96 8x8, planets, shadow), 'j2' (dyn2: J2, Moon, Sun) or a dict of force.propagate options."""
    if model == "j2":
        return dyn2.prop_both(jd0, y0, jd, A, 2)
    return force.prop_both(jd0, y0, jd, A, **(model if isinstance(model, dict) else {}))


def residuals(p, O, jd0, weights="fo", mask=None, model="force"):
    yo = prop(jd0, p[:6], O["jd_tt"], p[6:9], model)
    dra, dde, al, cr = obs.residuals_at(yo, O)
    if weights == "fo":
        sa, sc = O["sig_along"], O["sig_cross"]
    elif weights == "no timing":
        sa, sc = O["sig"], O["sig"]
    else:
        sa = sc = np.full(len(al), float(weights))
    m = np.ones(len(al), bool) if mask is None else mask
    return np.concatenate([(al / sa)[m], (cr / sc)[m]]), dict(dra=dra, dde=dde, al=al, cr=cr)


def fit(name, O, jd0, p0, free=range(7), verbose=True, max_nfev=60, **kw):
    """Levenberg-Marquardt with a finite-difference Jacobian from one vectorised propagation per step."""
    free = np.array(list(free))
    p0 = np.asarray(p0, float).copy()
    step = SCALE[free] * 1e-2
    weights = kw.get("weights", "fo"); mask = kw.get("mask"); model = kw.get("model", "force")
    m = np.ones(len(O["jd_tt"]), bool) if mask is None else mask
    if weights == "fo":
        sa, sc = O["sig_along"], O["sig_cross"]
    elif weights == "no timing":
        sa, sc = O["sig"], O["sig"]
    else:
        sa = sc = np.full(len(m), float(weights))

    def many(P):                               # P (N,9) -> normalised residuals (2*nobs, N)
        y = prop(jd0, P[:, :6].T.copy(), O["jd_tt"], P[:, 6:].T.copy(), model)   # (T,6,N)
        dra, dde, al, cr = obs.residuals_at(np.moveaxis(y, 2, 0), O)                       # (N,T)
        return np.vstack([(al / sa)[:, m].T, (cr / sc)[:, m].T])

    cache = {}

    def fun(x):
        p = p0.copy(); p[free] = x
        P = np.vstack([p] + [p + np.eye(NPAR)[k] * s for k, s in zip(free, step)])
        R = many(P)
        cache["x"] = x.copy(); cache["J"] = (R[:, 1:] - R[:, :1]) / step
        return R[:, 0]

    def jac(x):
        if "x" not in cache or not np.array_equal(cache["x"], x):
            fun(x)
        return cache["J"]

    sol = least_squares(fun, p0[free], jac=jac, x_scale=SCALE[free], method="lm", xtol=1e-14, ftol=1e-12, gtol=1e-14,
                        max_nfev=max_nfev)
    p = p0.copy(); p[free] = sol.x
    r, raw = residuals(p, O, jd0, weights, mask, model)
    J = jac(sol.x)
    cov = np.zeros((NPAR, NPAR))
    cov[np.ix_(free, free)] = np.linalg.inv(J.T @ J)
    rms = np.sqrt(np.mean((raw["dra"][m] ** 2 + raw["dde"][m] ** 2)))
    if verbose:
        print(f"{name:30s} chi2 {r @ r:8.1f}/{len(r)}  rms {rms:5.2f}\"  A [e-12] {np.round(p[6:9] * 1e12, 2)}  "
              f"AMR {p[6] / dyn2.P_SRP:.5f} ± {np.sqrt(cov[6, 6]) / dyn2.P_SRP:.5f}  nfev {sol.nfev}", flush=True)
    return dict(name=name, p=p, cov=cov, chi2=float(r @ r), nres=len(r), nfree=len(free), rms=rms, **raw)


def elements_line(jd, y):
    el = dyn2.elements(y[:3], y[3:6])
    return (f"a {el['a']:.1f} km  e {el['e']:.6f}  i {el['i']:.4f}  node {el['raan']:.4f}  argp {el['argp']:.4f}  "
            f"q {el['q']:.0f}  Q {el['Q']:.0f}  P {el['P']:.4f} d")
