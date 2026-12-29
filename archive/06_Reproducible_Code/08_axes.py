"""08_axes.py -- EXPLORATORY after V2/V3: are the same-chromosome signals (negative in fishes, positive in birds and Lepidoptera) really chromosome-wide, or genome-wide trends along position and chromosome length?
In every species, relative sizes are regressed on region covariates; the trend is removed; correlations and the variance ratio are recomputed."""
import sys, importlib, regions as G, pandas as pd, numpy as np, json, warnings; warnings.filterwarnings("ignore"); C6 = importlib.import_module("06_coherence"); rel0 = G.relative; rows = []
def covs(g, k):
    W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; X = G.blocks(W, ch, k) if k > 1 else W; q = p[p.species.isin(X.index)].copy(); e = q.groupby(["species", "chrom"]).mid.agg(["min", "max"]); q = q.join(e, on=["species", "chrom"]); q["L"] = q["max"] - q["min"]; q["pos"] = np.minimum(q.mid - q["min"], q["max"] - q.mid) / q.L.clip(lower=1); q["rl"] = np.log(q.L.clip(lower=1e5)) - np.log(q.L.clip(lower=1e5)).groupby(q.species).transform("mean"); m = q.groupby("gene")[["pos", "rl"]].median(); f = {c: (ch[c[0]][c[1]].split("|") if k > 1 else c.split("|"))[0] for c in X.columns}; return pd.DataFrame(m.reindex([f[c] for c in X.columns]).values, index=X.columns, columns=["pos", "rl"]).assign(ll=np.log(X.median()))
cur = {}
def patched(X, it=60):
    s, R, c = rel0(X, it); Z = cur["Z"].reindex(X.columns); Z = Z.fillna(Z.median()); M = [np.ones(len(Z))]
    for v in cur["use"]: z = (Z[v] - Z[v].mean()) / Z[v].std(); M += [z, z ** 2 - (z ** 2).mean()]
    M = np.array(M).T.astype(float); A = R.values.copy()
    for i in range(len(A)): o = np.isfinite(A[i]); A[i, o] -= M[o] @ np.linalg.lstsq(M[o], A[i, o], rcond=None)[0]
    A -= np.nanmean(A, 0); return s, pd.DataFrame(A, R.index, R.columns), c
for g, k in ([("lep", 4), ("fishes", 1), ("birds", 1), ("mammals", 1)] if len(sys.argv) == 1 else [(a, 1) for a in sys.argv[1:]]):
    cur["Z"] = covs(g, k)
    for use in ([], ["ll"], ["ll", "pos"], ["ll", "pos", "rl"]):
        cur["use"] = use; G.relative = patched if use else rel0; o, _ = C6.analyse(g, k=k, B=600); rows.append(dict(group=g, removed="+".join(use) or "nothing", **{a: o[a] for a in ("VR", "r_far", "r_neighbour", "r_other")}, VR_lo=o["VR_ci"][0], VR_hi=o["VR_ci"][1], far_lo=o["r_far_ci"][0], far_hi=o["r_far_ci"][1])); print({a: (round(float(b), 3) if not isinstance(b, str) else b) for a, b in rows[-1].items()}, flush=True)
pd.DataFrame(rows).to_csv(G.H + "/tables/coherence_axes%s.csv" % ("_new" if len(sys.argv) > 1 else ""), index=False)
