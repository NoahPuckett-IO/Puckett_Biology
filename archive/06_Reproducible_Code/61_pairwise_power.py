"""61_pairwise_power.py -- before opening plants: does pairwise.py reproduce the known animal results, what is its power for a plant-sized sample (about 40 pairs, 7 to 14 chromosomes, 8 to 40 regions each), and is its false-positive rate right?"""
import importlib, numpy as np, pandas as pd, pairwise as P, warnings; warnings.filterwarnings("ignore"); S = P.S; X = importlib.import_module("52_shift_axes"); C6 = S.C6; rows = []; B = {}
for g in ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"]:
    W, p, ch = C6.load(g); T = S.TREES[g.replace("_new", "")](); pr = S.disjoint_pairs(T, sorted(p.species.unique())); F = P.frames(p, pr); B[g] = X.slopes(F); r = dict(group=g, regions_per_unit=B[g].n.median())
    for v in ("len", "pos", "bp"): q = S.test(B[g].rename(columns={v: "d"})[["pair", "chrom", "d"]], B=1000); r.update({v: q["coordination"], v + "_p": q["p"], "pairs": q["pairs"]})
    rows.append(r); print({k: round(x, 3) if isinstance(x, float) else x for k, x in r.items()}, flush=True)
pd.DataFrame(rows).to_csv(S.G.H + "/tables/pairwise_animals.csv", index=False)
rng = np.random.default_rng(1); out = []
for g in B:
    for v in ("pos", "len"):
        for null in (0, 1):
            hit = []
            for _ in range(150):
                D = B[g].rename(columns={v: "d"})[["pair", "chrom", "d"]]; ks = rng.choice(D.pair.unique(), min(40, D.pair.nunique()), replace=False); q = []
                for k in ks: h = D[D.pair == k]; q.append(h.sample(min(len(h), rng.integers(7, 13)), random_state=int(rng.integers(1e9))))
                D = pd.concat(q)
                if null: D["d"] *= rng.choice([-1, 1], len(D))
                hit.append(S.test(D, B=200, seed=int(rng.integers(1e9)))["p"] < .05)
            out.append(dict(group=g, slope=v, null=null, rate=np.mean(hit))); print(out[-1], flush=True)
pd.DataFrame(out).to_csv(S.G.H + "/tables/pairwise_power.csv", index=False)
