"""57_other_groups.py -- the pairwise coordination test in amphibians and in three insect orders (frozen plan FROZEN_PLAN_OTHER.md)."""
import pandas as pd, numpy as np, pairwise as P, importlib, vert, warnings; warnings.filterwarnings("ignore"); S = P.S; G = S.G; X = importlib.import_module("52_shift_axes"); rows = []; keep = []
s = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); lin = {int(t): str(l).split(";") for t, l in zip(s.taxid, s.lineage)}; sp2 = {str(v).replace(" ", "_"): int(k) for k, v in zip(s.taxid, s.species)}
def slopes(p, lins): pr = P.taxonomy_pairs(lins); return X.slopes(P.frames(p, [(a, b, np.nan) for a, b, _ in pr]))
g = {t: d.rename(columns={"acc": "chrom"})[["chrom", "mid"]] for t, d in vert.load_genes(G.R0 + "/data/genes/amphibians.genes.tsv.gz").items() if t in lin}; B = {"amphibians": slopes(pd.concat([d.reset_index().rename(columns={"sym": "gene"}).assign(species=t) for t, d in g.items()]), {t: lin[t] for t in g})}; ins = []
for k, o in enumerate(("coleoptera", "diptera", "hymenoptera")):
    p = pd.read_pickle(f"inputs/{o}_positions.pkl"); key = {x: sp2.get(str(x).replace(" ", "_")) for x in p.species.unique()}; B[o] = slopes(p, {x: lin[v] for x, v in key.items() if v in lin}); ins.append(B[o].assign(pair=B[o].pair + 1000 * k))
B["insect orders pooled"] = pd.concat(ins); rng = np.random.default_rng(5)
for g_, b in B.items():
    for v in ("pos", "len"):
        D = b.rename(columns={v: "d"})[["pair", "chrom", "d"]]; r = S.test(D, B=10000, seed=1); rows.append(dict(group=g_, slope=v, **r)); print(g_, v, {a: round(x, 4) for a, x in r.items()}, flush=True)
pd.DataFrame(rows).to_csv("tables/other_groups.csv", index=False)
