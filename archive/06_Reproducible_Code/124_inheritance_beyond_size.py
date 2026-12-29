"""124_inheritance_beyond_size.py -- EXPLORATORY. Is placement inherited beyond genome size and chromosome number, inside each data set? Index r1 from one random half of the chromosomes, r2 from the other half. From both, the part explained by size (measured on the half NOT used for that index), log chromosome number and log contig N50 is removed, by ordinary (OLS) or by phylogenetic (GLS, Brownian covariance) regression. Then r2 of each species is predicted from r1 of all OTHER species by Brownian kriging; score = correlation of predicted and observed, mean of 20 splits. Null: species labels of (r1, r2) permuted together over the tree, 2,000 times, the same permutations for every split. Different species AND different chromosomes, so neither shared error nor local inheritance can pass."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); T4 = importlib.import_module("114_trait_tests"); T, S, C6, G = T4.T, T4.S, T4.C6, T4.G; rng = np.random.default_rng(3); sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).sort_values("contig_n50", ascending=False); sc["k"] = sc.species.str.split().str[:2].str.join("_"); sc = sc.drop_duplicates("k").set_index("k"); rows = []
def loo(V, y):
    import scipy.optimize as so; n = len(y); o = np.ones(n)
    def f(h): C = h * V + (1 - h) * np.eye(n); c = np.linalg.cholesky(C + 1e-10 * np.eye(n)); a = np.linalg.solve(c, np.c_[y, o]); r = a[:, 0] - a[:, 1] * (a[:, 1] @ a[:, 0]) / (a[:, 1] @ a[:, 1]); return .5 * n * np.log(r @ r) + np.log(np.diag(c)).sum()
    h = so.minimize_scalar(f, bounds=(.02, .98), method="bounded").x; K = np.zeros((n, n))
    for i in range(n): j = np.arange(n) != i; I = np.linalg.inv(h * V[np.ix_(j, j)] + (1 - h) * np.eye(n - 1)); w = I.sum(0) / I.sum(); k = h * V[i, j] @ I; K[i, j] = k + (1 - k.sum()) * w
    return K, h
def resid(y, X, V, how):
    X = np.c_[np.ones(len(y)), X]
    if how == "raw": return y - y.mean()
    if how == "OLS": return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    Ci = np.linalg.inv(.7 * V + .3 * np.eye(len(y))); b = np.linalg.solve(X.T @ Ci @ X, X.T @ Ci @ y); r = y - X[:, 1:] @ b[1:]; return r - r.mean()
for g in ("lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
    W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; tr = S.TREES[g.replace("_new", "")](); W = W[[s in tr.ix for s in W.index]]; W = W.loc[:, W.notna().mean() > .5]; sp = list(W.index); R, Y, x, l, cl = T4.setup(W, p, ch); V0 = tr.vcv(sp); V0 = V0 / V0.max(); inf = sc.reindex(sp); cv = np.c_[np.log(inf.n_chr.astype(float)), np.log(inf.contig_n50.astype(float))]; cv = np.where(np.isfinite(cv), cv, np.nanmedian(cv, 0)); res = {k: ([], [], []) for k in ("raw", "OLS", "GLS")}; N = len(sp); P0 = np.array([rng.permutation(N) for _ in range(2000)])  # ONE set of label permutations for all splits: the splits are not independent
    for _ in range(20):
        q = rng.permutation(cl.max() + 1)[: (cl.max() + 1) // 2]; m1 = np.isin(cl, q); m2 = (cl >= 0) & ~m1; e1, e2, s1, s2 = T4.slope(R, x, l, m1), T4.slope(R, x, l, m2), T4.size(Y, m1), T4.size(Y, m2); ok = np.isfinite(e1 + e2 + s1 + s2); V = V0[np.ix_(ok, ok)]; V = (V - V.min()) / (V - V.min()).max(); n = ok.sum(); z = lambda a: (a - a.mean(0)) / a.std(0).clip(1e-9)
        for k, (o, nu, hs) in res.items():
            r1, r2 = resid(e1[ok], np.c_[z(s2[ok]), z(cv[ok])], V, k), resid(e2[ok], np.c_[z(s1[ok]), z(cv[ok])], V, k); K, h = loo(V, r1); loc = np.cumsum(ok) - 1; Pm = np.array([loc[a[ok[a]]] for a in P0]); cr = lambda A, B: (lambda a, b: (a * b).sum(-1) / np.sqrt((a * a).sum(-1) * (b * b).sum(-1)))(A - A.mean(-1, keepdims=True), B - B.mean(-1, keepdims=True)); o.append(cr(K @ r1, r2)); hs.append(h); nu.append(cr(r1[Pm] @ K.T, r2[Pm]))
    for k, (o, nu, hs) in res.items(): nu = np.sort(np.mean(nu, 0)); rows.append(dict(group=g, removed=k, species=n, r=np.mean(o), null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= np.mean(o))) / 2001, signal=np.mean(hs))); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in rows[-1].items()}, flush=True)
pd.DataFrame(rows).to_csv("tables/inheritance_beyond_size.csv", index=False)
