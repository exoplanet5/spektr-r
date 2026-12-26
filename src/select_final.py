"""Step 12. Solutions that get a posterior -> data/inversion_modes.json: A, B, E free axis; C mass budget; D mass budget, opposite sense."""
import glob, json, os
OUT = os.environ.get("SEARCH_DIR", "data/search"); out = {}
for m in "ABE": f = json.load(open(f"{OUT}/start_{m}.json")); out[m] = dict(model="free", objective=f["objective"], delta=round(f["wing"] / 7.5) * 7.5, x=f["x"])
for m, g in (("C", "hop_mass_*"), ("D", "opp_*")): q = min((json.load(open(f)) for f in glob.glob(f"{OUT}/{g}.json")), key=lambda q: q["objective"]); out[m] = dict(model="mass", objective=q["objective"], delta=round(q["x"][-1] / 7.5) * 7.5, x=q["x"][:-1])
json.dump(out, open(os.environ.get("MODES_OUT", "data/inversion_modes.json"), "w"), indent=1); print({k: (q["model"], round(q["objective"]), q["delta"], round(q["x"][0] % 360), round(q["x"][1])) for k, q in out.items()})
