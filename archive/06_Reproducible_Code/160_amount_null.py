"""160_amount_null.py -- final adversarial test of finding 1 (placement shifts agree across chromosomes), built on the lesson of the bird loss result (a genome-wide rate difference interacting with a position-dependent covariate can imitate coordination).
Null: within each pair, the region-length ratio z is permuted among regions in the same quintile of local region length ll, across all chromosomes and positions. This keeps the pair's overall amount of change and any dependence of change on region length (including non-linear dependence, e.g. long repeat-rich regions expanding more), the real noise and every chromosome's set of positions; it destroys only a link between change and position. The frozen-style statistic (85 slopes -> standard -> 50_shift coordination) is recomputed. 100 permutations per set (lep: 50, it is 80 times larger).
Writes tables/amount_null.csv."""
import importlib, sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); S = importlib.import_module("pairwise").S; rng = np.random.default_rng(160); out = []
sets = pd.read_pickle("inputs/frames_all.pkl"); sets.update({k: pd.read_pickle(f"inputs/frames_{k}.pkl") for k in ("sharks", "reptiles3", "amphibians3", "invertebrates", "fungi")})
only = sys.argv[1:] or list(sets)
stat = lambda f: S.test(M85.standard(M85.slopes(f))[["pair", "chrom", "d"]], B=10, seed=1)["coordination"]
for g in only:
    F = sets[g].reset_index(drop=True); q = F.groupby("pair").ll.transform(lambda s: pd.qcut(s, 5, labels=False, duplicates="drop")); grp = [ix.values for _, ix in F.groupby([F.pair, q]).groups.items()] if False else [np.asarray(v) for v in F.groupby([F.pair, q]).indices.values()]
    o = stat(F); nu = []; z = F.z.values
    for _ in range(50 if g == "lep" else 100):
        zz = z.copy()
        for ii in grp: zz[ii] = z[rng.permutation(ii)]
        nu.append(stat(F.assign(z=zz)))
    nu = np.array(nu); r = dict(set=g, observed=o, null_mean=nu.mean(), null_sd=nu.std(), null_95=np.percentile(nu, 95), permutations=len(nu), p=(1 + np.sum(nu >= o)) / (len(nu) + 1), excess_over_null_mean=o - nu.mean())
    out.append(r); print({a: (round(float(b), 4) if isinstance(b, (float, np.floating)) else b) for a, b in r.items()}, flush=True)
    pd.DataFrame(out).to_csv("tables/amount_null.csv" if not sys.argv[1:] else f"tables/amount_null_{'_'.join(only)}.csv", index=False)
