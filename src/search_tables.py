"""Brightness tables for the searches.   search_tables.py wing_angle ...   (skips those that exist)"""
import os, sys, time
import numpy as np, photomodel as PM, invert as IV
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True); T0 = time.time()
al = np.tile((.2, .45), (PM.NMAT, 1)); N = [IV.Night(np.load(f"data/lc_night{k}.npz"), 1, .03) for k in (1, 2)]
for d in map(float, sys.argv[1:]):
    if not os.path.exists(OUT + f"/T_{d:.1f}.npy"): np.save(OUT + f"/T_{d:.1f}.npy", np.stack([IV.make_table(PM.build(PM.geometry(), d, 8, 32), n.phase, al, 7.5) for n in N]))
print(f"tables ready, {time.time() - T0:.0f} s")
