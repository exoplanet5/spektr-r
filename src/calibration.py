"""Are the errors honest?  Truth against the posterior of the synthetic run (data/posterior_synth.npz)."""
import numpy as np, posterior as Q, results as RS
P = Q.Problem("synth"); z = np.load("data/posterior_synth.npz"); T = RS.derive(P, z["truth"]); D = [RS.derive(P, w[:-2]) for w in z["samples"][:600]]; hit = n = 0
print(f"steps {int(z['steps'])}, worst R-hat {z['rhat'].max():.2f}")
for k in ("ra", "dec", "dishL", "axX", "axY", "axZ", "wob", "P1", "P2", "I1", "I2", "delta"):
    a = np.array([d[k] for d in D]); t = T[k]
    if k in ("ra", "delta"): a = (a - t + 180) % 360 - 180 + t
    q = np.percentile(a, [2.5, 16, 50, 84, 97.5]); ok = q[0] <= t <= q[4]; hit += ok; n += 1; print(f"{k:6s} truth {t:9.4f}  median {q[2]:9.4f}  95 % {q[0]:9.4f} - {q[4]:9.4f}  offset {(t - q[2]) / max((q[3] - q[1]) / 2, 1e-9):+.1f} sigma {'' if ok else '  OUTSIDE'}")
print(f"{hit} of {n} true values inside the 95 % interval")
x = np.load("data/synth_reflectance.npy"); R = z["reflectance"]; h = m = 0
for i, nm in enumerate(RS.PM.MATERIALS):
    for lab, t, a in (("diffuse", x[3 * i], R[:, 3 * i]), ("glossy", x[3 * i + 1] + x[3 * i + 2], R[:, 3 * i + 1] + R[:, 3 * i + 2])):
        if P.hi[3 * i + 1] == 0 and lab == "glossy": continue
        q = np.percentile(a, [2.5, 50, 97.5]); ok = q[0] - 1e-6 <= t <= q[2] + 1e-6; h += ok; m += 1; print(f"{nm:16s} {lab:8s} truth {t:.2f}  median {q[1]:.2f}  95 % {q[0]:.2f} - {q[2]:.2f} {'' if ok else '  OUTSIDE'}")
print(f"{h} of {m} true reflectances inside the 95 % interval")
