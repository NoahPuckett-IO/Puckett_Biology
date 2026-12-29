"""114_trait_tests.py -- EXPLORATORY. (1) Is the placement index a property of the whole genome? Correlation over species between E measured on one random half of the chromosomes and E on the other half. (2) The same for phylogenetically independent differences (disjoint pairs). (3) Phylogenetic regression of E on genome size, with E from one half of the chromosomes and size from the OTHER half, so that no region enters both; and on chromosome number, contig N50 and assembly year as controls. Errors of E are known and enter the covariance."""
import importlib, numpy as np, pandas as pd, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); T = importlib.import_module("112_trait"); S, C6, G = T.S, T.C6, T.G; rng = np.random.default_rng(0)
def setup(W, p, ch):
    pos, L, K = S.layout(W, p); u = np.nanmean(pos, axis=0); s, R, c = G.relative(W); R = R.clip(*np.nanpercentile(R.values, [2, 98])).values; ref = int(np.argmax([np.sum(pd.notna(K[i])) for i in range(len(W))])); cl = pd.factorize(pd.Series(K[ref]))[0]; return R, np.log(W.values), 1 - 2 * u, c.values, cl
def slope(R, x, l, m):
    out = np.full(len(R), np.nan)
    for i in range(len(R)):
        ok = np.isfinite(R[i]) & np.isfinite(x) & m
        if ok.sum() >= 25: out[i] = np.linalg.lstsq(np.c_[np.ones(ok.sum()), l[ok] - l[ok].mean(), x[ok]], R[i, ok], rcond=None)[0][-1]
    return out
def size(Y, m): Y = Y[:, m]; c = np.nanmean(Y - np.nanmean(Y, axis=1, keepdims=True), axis=0); return np.nanmean(Y - c, axis=1)
def pgls(y, X, V, se=None):
    """generalised least squares, Brownian covariance scaled by likelihood plus noise; returns slope, se, t-test p for each column of X (standardised)"""
    import scipy.optimize as so; n = len(y); X = np.c_[np.ones(n), X]; s2 = np.zeros(n) if se is None else se ** 2
    def f(th, full=False):
        C = np.exp(th[0]) * V + np.exp(th[1]) * np.eye(n) + np.diag(s2); c = np.linalg.cholesky(C + 1e-12 * np.eye(n)); A, b = np.linalg.solve(c, X), np.linalg.solve(c, y); XX = A.T @ A; be = np.linalg.solve(XX, A.T @ b); r = b - A @ be; l = .5 * r @ r + np.log(np.diag(c)).sum() + .5 * np.linalg.slogdet(XX)[1]; return (be, np.linalg.inv(XX), r) if full else l
    v = np.var(y); r = min((so.minimize(f, [np.log(v * a), np.log(v * b)], method="Nelder-Mead") for a, b in ((1, .1), (.1, .5), (2, .01))), key=lambda r: r.fun); be, I, e = f(r.x, True); sg = e @ e / (n - X.shape[1]); s = np.sqrt(np.diag(I) * sg); return be[1:], s[1:], 2 * st.t.sf(np.abs(be / s)[1:], n - X.shape[1])
if __name__ == "__main__":
    sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).sort_values("contig_n50", ascending=False); sc["k"] = sc.species.str.split().str[:2].str.join("_"); sc = sc.drop_duplicates("k").set_index("k"); rows = []
    for g in ("lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
        W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; tr = S.TREES[g.replace("_new", "")](); W = W[[s in tr.ix for s in W.index]]; W = W.loc[:, W.notna().mean() > .5]; sp = list(W.index); R, Y, x, l, cl = setup(W, p, ch); V = tr.vcv(sp); V = V / V.max(); pr = [(sp.index(a), sp.index(b)) for a, b, _ in S.disjoint_pairs(tr, sp)]; a_, b_, c_ = [], [], []
        for k in range(20):
            q = rng.permutation(cl.max() + 1)[: (cl.max() + 1) // 2]; m1 = np.isin(cl, q); m2 = (cl >= 0) & ~m1; e1, e2, s2 = slope(R, x, l, m1), slope(R, x, l, m2), size(Y, m2); ok = np.isfinite(e1 + e2 + s2)
            if ok.sum() < 20: continue
            a_.append(np.corrcoef(e1[ok], e2[ok])[0, 1]); d = np.array([(e1[i] - e1[j], e2[i] - e2[j]) for i, j in pr if ok[i] and ok[j]]); b_.append(np.sum(d[:, 0] * d[:, 1]) / np.sqrt(np.sum(d[:, 0] ** 2) * np.sum(d[:, 1] ** 2))); be, se, pv = pgls(e1[ok], s2[ok][:, None], V[np.ix_(ok, ok)]); c_.append((be[0], se[0], pv[0]))
        c_ = np.array(c_); E = slope(R, x, l, cl >= 0); sz = size(Y, np.ones(Y.shape[1], bool)); inf = sc.reindex(sp); cov = dict(size=sz, log_chromosomes=np.log(inf.n_chr.astype(float).values), log_contig_n50=np.log10(inf.contig_n50.astype(float).values), assembly_length=np.log(inf.total_length.astype(float).values)); r = dict(group=g, species=len(sp), split_half_r=np.mean(a_), split_half_r_pairs=np.mean(b_), size_slope=np.median(c_[:, 0]), size_se=np.median(c_[:, 1]), size_p=np.median(c_[:, 2]), share_p05=np.mean(c_[:, 2] < .05))
        for k in ("log_chromosomes", "log_contig_n50", "assembly_length"):
            v = cov[k]; ok = np.isfinite(v + E)
            if ok.sum() > 20 and np.std(v[ok]) > 0: be, se, pv = pgls(E[ok], v[ok][:, None], V[np.ix_(ok, ok)]); r[k] = be[0]; r[k + "_p"] = pv[0]
        rows.append(r); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in r.items()}, flush=True)
    pd.DataFrame(rows).to_csv("tables/trait_tests.csv", index=False)
