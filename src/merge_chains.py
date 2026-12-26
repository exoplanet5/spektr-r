"""Step 13. Chains -> samples: burn-in, convergence, reflectance draws.   merge_chains.py MODE...  -> data/posterior_<mode>.npz"""
import glob, sys
import numpy as np, posterior as Q


def rhat(c):
    """Split R-hat over ensembles (or halves of the walkers of one ensemble); c: list of (steps, walkers, dims)."""
    g = [x for a in c for x in (a[: len(a) // 2], a[len(a) // 2:])] if len(c) > 1 else [c[0][: len(c[0]) // 2, ::2], c[0][: len(c[0]) // 2, 1::2], c[0][len(c[0]) // 2:, ::2], c[0][len(c[0]) // 2:, 1::2]]
    m = np.array([x.reshape(-1, x.shape[2]).mean(0) for x in g]); v = np.array([x.reshape(-1, x.shape[2]).var(0) for x in g]).mean(0); return np.sqrt(1 + m.var(0, ddof=1) / v)


def merge(mode, n=600):
    P = Q.Problem(mode, half=1) if mode != "synth" else Q.Problem(mode); Z = [np.load(f) for f in sorted(glob.glob(f"data/posterior_{mode}_[0-9].npz"))]; C = [z["chain"][int(.4 * len(z["chain"])):] for z in Z]; rng = np.random.default_rng(4)
    if mode == "synth":
        t = Z[0]["truth"]; x = np.load("data/synth_reflectance.npy"); r = np.random.default_rng(77); y = P.basis(t) @ x + np.concatenate([np.linalg.solve(P.W[k], r.normal(size=len(m.t))) for k, m in enumerate(P.N)])
        for k, q in enumerate(P.sl): P.wy[k] = P.W[k] @ y[q]
    f = np.concatenate([c.reshape(-1, c.shape[2]) for c in C]); s = f[rng.integers(len(f), size=n)]; R = np.array([Q.draw(P, w, i) for i, w in enumerate(s)]); rh = rhat(C); b = max(Z, key=lambda z: z["logp"].max()); r2 = np.array([Q.draw(P, w, 9000 + i) for i, w in enumerate(s[:60])])
    np.savez(f"data/posterior_{mode}.npz", samples=s, reflectance=R, best=b["best"], logp=np.array([z["logp"].max() for z in Z]), names=b["names"], rhat=rh, steps=sum(int(z["steps"]) for z in Z), truth=b["truth"], model=b["model"], nens=len(Z))
    print(f"{mode}: {len(Z)} ensemble(s), {[int(z['steps']) for z in Z]} steps, best ln posterior {[round(float(z['logp'].max()), 1) for z in Z]}, median ln posterior {np.median(np.concatenate([z['logp'][int(.4 * len(z['logp'])):].ravel() for z in Z])):.1f}, R-hat median {np.median(rh):.2f} worst {rh.max():.2f} ({b['names'][rh.argmax()]}); reflectance redraw differs by {np.abs(r2.mean(0) - R[:60].mean(0)).max():.3f} at most", flush=True)


if __name__ == "__main__":
    from multiprocessing import Pool
    with Pool(min(6, len(sys.argv) - 1)) as p: p.map(merge, sys.argv[1:])
