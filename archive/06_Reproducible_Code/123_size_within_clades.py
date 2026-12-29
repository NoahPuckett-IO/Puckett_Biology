"""123_size_within_clades.py -- EXPLORATORY. Does the link between placement and genome expansion rest on one deep split? Phylogenetic regression (index on one half of the chromosomes, size on the other, 16 splits, medians) inside clades: passerines and other birds; and on phylogenetically independent pairs (slope through the origin, sign-flip P)."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); T4 = importlib.import_module("114_trait_tests"); S, C6, G = T4.S, T4.C6, T4.G; rng = np.random.default_rng(0); sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False); sc["k"] = sc.species.str.split().str[:2].str.join("_"); sc = sc.drop_duplicates("k").set_index("k"); rows = []
for g in ("birds", "birds_new", "fishes", "fishes_new", "mammals", "mammals_new"):
    W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; tr = S.TREES[g.replace("_new", "")](); W = W[[s in tr.ix for s in W.index]]; W = W.loc[:, W.notna().mean() > .5]; sp = list(W.index); R, Y, x, l, cl = T4.setup(W, p, ch); o = sc.order.reindex(sp).fillna("?"); V = tr.vcv(sp); V = V / V.max(); top = o.value_counts().index[0]; sets = {"all": np.ones(len(sp), bool), top: (o == top).values, "all but " + top: (o != top).values}; pr = [(sp.index(a), sp.index(b)) for a, b, _ in S.disjoint_pairs(tr, sp)]; K = {k: [] for k in sets}; D = []
    for _ in range(16):
        q = rng.permutation(cl.max() + 1)[: (cl.max() + 1) // 2]; m1 = np.isin(cl, q); m2 = (cl >= 0) & ~m1; e, s = T4.slope(R, x, l, m1), T4.size(Y, m2)
        for k, m in sets.items():
            ok = np.isfinite(e + s) & m
            if ok.sum() >= 15: U = V[np.ix_(ok, ok)]; b, se, pv = T4.pgls(e[ok], s[ok][:, None], U - U.min()); K[k].append((b[0], se[0], pv[0], ok.sum()))
        D.append([(s[i] - s[j], e[i] - e[j]) for i, j in pr])
    for k, v in K.items():
        if v: a = np.median(np.array(v), axis=0); rows.append(dict(group=g, set=k, n=int(a[3]), slope=a[0], se=a[1], p=a[2]))
    D = np.array(D); d = np.nanmean(D, axis=0); d = d[np.isfinite(d).all(1)]; f = lambda y: np.sum(d[:, 0] * y) / np.sqrt(np.sum(d[:, 0] ** 2) * np.sum(y ** 2)); r = f(d[:, 1]); nu = [f(d[:, 1] * rng.choice([-1, 1], len(d))) for _ in range(5000)]; rows.append(dict(group=g, set="independent pairs", n=len(d), slope=np.sum(d[:, 0] * d[:, 1]) / np.sum(d[:, 0] ** 2), r=r, p=(1 + np.sum(np.abs(nu) >= abs(r))) / 5001))
Q = pd.DataFrame(rows); Q.to_csv("tables/size_within_clades.csv", index=False); print(Q.round(4).to_string())
