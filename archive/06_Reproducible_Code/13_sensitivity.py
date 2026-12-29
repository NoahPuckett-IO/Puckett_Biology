"""13_sensitivity.py -- does the answer depend on the cut-off for 'distant', on block size, or on a few species? (exploratory robustness)"""
import importlib, regions as G, pandas as pd, numpy as np, warnings; warnings.filterwarnings("ignore"); C6 = importlib.import_module("06_coherence"); rows = []; rng = np.random.default_rng(0)
def add(g, what, **k): o, _ = C6.analyse(g, B=400, **k); rows.append(dict(group=g, change=what, VR=o["VR"], lo=o["VR_ci"][0], hi=o["VR_ci"][1], r_far=o["r_far"], far_lo=o["r_far_ci"][0], far_hi=o["r_far_ci"][1], r_neighbour=o["r_neighbour"])); print({a: (round(float(b), 3) if not isinstance(b, str) else b) for a, b in rows[-1].items()}, flush=True)
for g in ("lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
    k = 4 if g == "lep" else 1
    for f in (.005, .02): add(g, f"distant = over {f:.1%} of genome", far=f, k=k)
    W, p, ch = C6.load(g); sp = rng.permutation(W.index)
    for h in (0, 1): add(g, f"random half of species {h + 1}", W=W.loc[sorted(sp[h::2])], p=p, ch=ch, k=k)
for k in (2, 8, 16): add("lep", f"blocks of {k} regions", k=k)
pd.DataFrame(rows).to_csv(G.H + "/tables/coherence_sensitivity.csv", index=False)
