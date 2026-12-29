"""112_trait.py -- EXPLORATORY. Placement as a species trait on the tree, using all species instead of disjoint pairs.
E(s) = slope, over conserved regions, of relative region length in species s on closeness to the chromosome end (region mean over species), region length held constant. High E: DNA sits near chromosome ends, compared with relatives. Standard error: jackknife over chromosomes.
1. Models on the tree, with the known errors: white noise (no inheritance), Brownian motion (gradual, variance grows with time), Ornstein-Uhlenbeck (pulled back). 2. Are changes jumpy? Excess kurtosis of standardised independent contrasts against simulations of the best steady model with the same errors. A jump model is NOT the only reading of heavy tails: rates that differ between lineages give them too, so (3) asks whether contrast size repeats between sister clades (rates inherited) or not."""
import importlib, sys, numpy as np, pandas as pd, scipy.optimize as so, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); S = importlib.import_module("50_shift"); C6 = S.C6; G = S.G; rng = np.random.default_rng(0)
def trait(g):
    W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; T = S.TREES[g.replace("_new", "")](); W = W[[s in T.ix for s in W.index]]; W = W.loc[:, W.notna().mean() > .5]; pos, L, K = S.layout(W, p); u = np.nanmean(pos, axis=0); x = 1 - 2 * u; s, R, c = G.relative(W); l = c.values; R = R.clip(*np.nanpercentile(R.values, [2, 98])).values; cl = np.empty(W.shape[1], int); ix = {c_: i for i, c_ in enumerate(W.columns)}
    cl[:] = -1
    for i, k in enumerate(ch):
        for r in k:
            if r in ix: cl[ix[r]] = i
    ref = int(np.argmax([np.sum(pd.notna(K[i])) for i in range(len(W))])); chrom = pd.factorize(pd.Series(K[ref]))[0]; cl = np.where(chrom >= 0, chrom, -1); E, se = [], []
    for i in range(len(W)):
        ok = np.isfinite(R[i]) & np.isfinite(x) & (cl >= 0); M = np.c_[np.ones(ok.sum()), l[ok] - l[ok].mean(), x[ok]]; y = R[i, ok]; k = cl[ok]; f = lambda m: np.linalg.lstsq(M[m], y[m], rcond=None)[0][-1]; E.append(f(np.ones(len(y), bool))); q = np.unique(k); J = np.array([f(k != a) for a in q]); se.append(np.sqrt((len(q) - 1) / len(q) * np.sum((J - J.mean()) ** 2)))
    return list(W.index), np.array(E), np.array(se), T, s.values
def lik(th, kind, E, se, V):
    v = np.exp(np.clip(th, -30, 30)); n = len(E); t = np.diag(V); D = t[:, None] + t[None] - 2 * V; C = dict(WN=lambda: v[0] * np.eye(n), BM=lambda: v[0] * V, OU=lambda: v[0] * np.exp(-v[1] * D))[kind]() + np.diag(se ** 2 + 1e-10); c = np.linalg.cholesky(C + 1e-10 * np.eye(n)); o = np.ones(n); a = np.linalg.solve(c, np.c_[E, o]); m = a[:, 1] @ a[:, 0] / (a[:, 1] @ a[:, 1]); r = a[:, 0] - m * a[:, 1]; return .5 * r @ r + np.log(np.diag(c)).sum() + .5 * n * np.log(2 * np.pi), C
def fit(kind, E, se, V):
    v0, t = np.var(E), V.max(); st_ = dict(WN=[[np.log(v0)]], BM=[[np.log(v0 / t)], [np.log(v0 / t) - 2]], OU=[[np.log(v0), np.log(a / t)] for a in (.5, 3, 20)])[kind]; f = lambda th: lik(th, kind, E, se, V)[0]; r = min((so.minimize(f, s, method="Nelder-Mead", options=dict(maxiter=800)) for s in st_), key=lambda r: r.fun); return r.x, -r.fun
def contrasts(T, sp, E, se, C=None):
    """independent contrasts on the (pruned) tree under Brownian motion with rate k and known errors: whitening by the covariance, ordered as in the tree -> use pairwise-disjoint contrasts instead: cherries and deeper sister clades"""
    pr = S.disjoint_pairs(T, sp); i = {s: k for k, s in enumerate(sp)}; return [(i[a], i[b], t) for a, b, t in pr]
if __name__ == "__main__":
    rows, spp = [], []
    for g in ("lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
        sp, E, se, T, size = trait(g); V = T.vcv(sp); V = V / V.max(); n = len(sp); spp.append(pd.DataFrame(dict(group=g, species=sp, E=E, se=se, size=size))); r = dict(group=g, species=n, sd=E.std(), median_se=np.median(se)); L = {}
        for k in ("WN", "BM", "OU"): th, ll = fit(k, E, se, V); L[k] = (th, ll); r["AIC_" + k] = 2 * len(th) - 2 * ll
        r["OU_half_life_in_tree_depths"] = np.log(2) / (2 * np.exp(L["OU"][0][1])) * 1.; best = min(("BM", "OU"), key=lambda k: r["AIC_" + k]); C = lik(L[best][0], best, E, se, V)[1]; c = np.linalg.cholesky(C + 1e-10 * np.eye(n)); w = lambda e: (lambda a: np.linalg.solve(c, e) - a * np.linalg.solve(c, np.ones(n)))(np.linalg.solve(c, np.ones(n)) @ np.linalg.solve(c, e) / np.sum(np.linalg.solve(c, np.ones(n)) ** 2)); k0 = st.kurtosis(w(E)); sim = [st.kurtosis(w(c @ rng.standard_normal(n))) for _ in range(4000)]; r.update(best=best, kurtosis=k0, p_kurtosis=(1 + np.sum(np.array(sim) >= k0)) / 4001, r_size=st.spearmanr(E, size)[0]); rows.append(r); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in r.items()}, flush=True)
    pd.DataFrame(rows).to_csv("tables/trait_models.csv", index=False); pd.concat(spp).to_csv("tables/trait_species.csv", index=False)
