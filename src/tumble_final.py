"""Collect the spin and wobble solutions, derive their angles, test them against the flashes, and choose the one that the
figures and tumbling_3d.html show.

  src/tumble_final.py           -> data/tumble_solutions.csv, data/tumble_final.npz
The choice is the wobble solution with the lowest chi2 of the smooth curve (the spin-only one if no wobble run exists).
"""
import csv, math, sys
import numpy as np
import tumble as TB, fit_tumble as FT

ECL = TB.ECL


def sun_area(par, D, P2, n=240):
    """Mean area presented to the Sun over one wobble period (m^2): sum of A cos(i) over facets lit by the Sun."""
    tt = np.linspace(0, P2, n, endpoint=False)
    R = FT.attitude(par, tt)[0]
    P, Nn, A, C, K = TB.build_body(round(float(par.get("delta", 0.0)), 1))
    S0 = D["S"].mean(0); S0 /= np.linalg.norm(S0)
    out = np.zeros(n)
    for k in range(n):
        sb = R[k].T @ S0
        ci = Nn @ sb
        for i in np.where(ci > 0)[0]:
            if TB._visible(P[i], sb, K[i]):
                out[k] += A[i] * ci[i]
    return float(out.mean()), float(out.min()), float(out.max())


def describe(par, D, per, M):
    c2, alb, _ = M.solve(par)
    L = TB.unit(par["ra"], par["dec"])
    Le = ECL @ L
    S0 = D["S"].mean(0); S0 /= np.linalg.norm(S0); O0 = D["O"].mean(0); O0 /= np.linalg.norm(O0)
    H = S0 + O0; H /= np.linalg.norm(H)
    ang = lambda a, b: math.degrees(math.acos(max(-1.0, min(1.0, float(a @ b)))))
    P2 = float(per["P2"])
    tt = np.arange(0, 2 * P2, 1.0)
    R, B, w0, I = FT.attitude(par, tt)
    e3 = B[:, 2]
    nut = np.degrees(np.arccos(np.clip(np.einsum("tij,j->ti", R, e3) @ L, -1, 1)))
    dish = np.degrees(np.arccos(np.clip(np.einsum("tij,j->ti", R, np.array([1.0, 0, 0])) @ L, -1, 1)))
    out = dict(chi2=c2, albedo=alb, L=L, ecl_lon=math.degrees(math.atan2(Le[1], Le[0])) % 360, ecl_lat=math.degrees(math.asin(Le[2])),
               L_sun=ang(L, S0), L_obs=ang(L, O0), L_bis=ang(L, H), axis_body=e3, axis_X=ang(e3, [1, 0, 0]), axis_Y=ang(e3, [0, 1, 0]),
               axis_Z=ang(e3, [0, 0, 1]), nut_min=float(nut.min()), nut_max=float(nut.max()), dish_min=float(dish.min()),
               dish_max=float(dish.max()), I=I)
    out["sun_area"] = sun_area(par, D, P2)
    G = FT.flash_groups(D, per)
    out["flash"] = {}
    for nm, (fi, qi) in G.items():
        if len(fi) >= 3:
            n, hf, hn, _ = FT.flash_normal(FT.bisector_paths(par, D, fi), FT.bisector_paths(par, D, qi))
            out["flash"][nm] = (hf, len(fi), hn, len(qi), n)
    return out


if __name__ == "__main__":
    D, mask = FT._context()
    per = np.load("data/lc_periods.npz")
    M = FT.Model(D, mask)
    Zs = np.load("data/tumble_spin.npz")
    sols = [("spin", "-", FT.spin_par(x), float(c)) for x, c in zip(Zs["x"], Zs["chi2"])]
    try:
        Zp = np.load("data/tumble_physical.npz")
        sols += [("physical", "sam", FT.phys_par(x), float(c)) for x, c in zip(Zp["x"], Zp["chi2"])]
    except FileNotFoundError:
        print("no physical run yet")
    try:
        Zw = np.load("data/tumble_wobble.npz")
        sols += [("wobble", str(m), FT.wob_par(x, str(m)), float(c)) for x, m, c in zip(Zw["x"], Zw["mode"], Zw["chi2"])]
    except FileNotFoundError:
        print("no wobble run yet: spin-only solutions")
    rows, descs = [], []
    for kind, mode, par, c in sols:
        d = describe(par, D, per, M)
        descs.append(d)
        fl = " ".join(f"{nm}:{v[0]}/{v[1]}|{v[2]}/{v[3]}" for nm, v in d["flash"].items())
        rows.append([kind, mode, f"{d['chi2']:.1f}", f"{par['ra']:.1f}", f"{par['dec']:.1f}", f"{d['ecl_lon']:.1f}", f"{d['ecl_lat']:.1f}",
                     f"{d['L_sun']:.1f}", f"{d['L_obs']:.1f}", f"{d['L_bis']:.1f}", f"{d['axis_X']:.1f}", f"{d['axis_Y']:.1f}", f"{d['axis_Z']:.1f}",
                     f"{par.get('delta', 0):.1f}", f"{par['P']:.4f}", f"{par.get('i1', 1):.3f}", f"{par.get('i2', 1):.3f}", f"{par.get('amp', 0):.4f}",
                     f"{d['nut_min']:.2f}", f"{d['nut_max']:.2f}", f"{d['dish_min']:.1f}", f"{d['dish_max']:.1f}"]
                    + [f"{a:.3f}" for a in d["albedo"]] + [f"{d['sun_area'][0]:.1f}", fl])
        print(" ".join(rows[-1]), flush=True)
    with open("data/tumble_solutions.csv", "w") as fp:
        w = csv.writer(fp)
        w.writerow(["kind", "mode", "chi2", "L_ra", "L_dec", "L_ecl_lon", "L_ecl_lat", "L_to_sun", "L_to_observer", "L_to_bisector",
                    "axis_to_X", "axis_to_Y", "axis_to_Z", "wing_angle", "P_s", "I1/I3", "I2/I3", "w_transverse/w3", "nutation_min", "nutation_max",
                    "dish_axis_to_L_min", "dish_axis_to_L_max", "alb_dish_front", "alb_dish_back", "alb_bus", "alb_cells", "alb_wing_back",
                    "mean_area_to_sun_m2", "flashes hit/all|quiet hit/all"])
        w.writerows(rows)
    kinds = np.array([s[0] for s in sols]); chi = np.array([d["chi2"] for d in descs])
    pick = np.where(kinds != "spin")[0] if (kinds != "spin").any() else np.arange(len(sols))
    k = int(pick[np.argmin(chi[pick])])
    if len(sys.argv) > 1:
        k = int(sys.argv[1])
    kind, mode, par, _ = sols[k]; d = descs[k]
    lab = (f"angular momentum RA {par['ra']:.0f}°, Dec {par['dec']:+.0f}°" + (f" · wobble {d['nut_min']:.1f}–{d['nut_max']:.1f}°" if kind == "wobble" else " · no wobble"))
    table = [["solution", f"{kind}{'' if mode == '-' else ' (' + mode + ')'}, χ² {d['chi2']:.0f} for {int(mask.sum())} points"],
             ["rotation period P₁", f"{float(per['P1']):.3f} ± {float(per['P1e']):.3f} s"],
             ["wobble period P₂", f"{float(per['P2']):.1f} ± {float(per['P2e']):.1f} s"],
             ["angular momentum (RA, Dec)", f"{par['ra']:.1f}°, {par['dec']:+.1f}°"],
             ["… ecliptic (λ, β)", f"{d['ecl_lon']:.1f}°, {d['ecl_lat']:+.1f}°"],
             ["… to the Sun / to P13", f"{d['L_sun']:.1f}° / {d['L_obs']:.1f}°"],
             ["turning axis in the body: to +X / +Y / +Z", f"{d['axis_X']:.0f}° / {d['axis_Y']:.0f}° / {d['axis_Z']:.0f}°"],
             ["dish axis to the angular momentum", f"{d['dish_min']:.1f}° – {d['dish_max']:.1f}°"],
             ["wobble (turning axis to angular momentum)", f"{d['nut_min']:.2f}° – {d['nut_max']:.2f}°"],
             ["moments I₁ : I₂ : I₃", f"{par.get('i1', 1):.3f} : {par.get('i2', 1):.3f} : 1"],
             ["solar wing angle about Y", f"{par.get('delta', 0):.0f}°"],
             ["albedo dish front / back", f"{d['albedo'][0]:.2f} / {d['albedo'][1]:.2f}"],
             ["albedo bus / cells / wing back", f"{d['albedo'][2]:.2f} / {d['albedo'][3]:.2f} / {d['albedo'][4]:.2f}"],
             ["mean area shown to the Sun", f"{d['sun_area'][0]:.0f} m² ({d['sun_area'][1]:.0f}–{d['sun_area'][2]:.0f})"]]
    note = ("One of several attitude solutions that fit the smooth light curve equally well (README, data/tumble_solutions.csv). "
            "Flashes are not in the model. Body: 10-m paraboloid, hexagonal bus, focal container, two wings; Lambert surfaces with shadowing.")
    S = np.array([[s[2]["ra"], s[2]["dec"], dd["chi2"], 0.0 if s[0] == "spin" else 1.0] for s, dd in zip(sols, descs)])
    np.savez("data/tumble_final.npz", par=np.array(par, dtype=object), label=lab, table=np.array(table, dtype=object), note=note,
             solutions=S, index=k, kind=kind, mode=mode)
    print("chosen:", k, kind, mode, lab)
