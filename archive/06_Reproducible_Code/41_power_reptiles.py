"""41_power_reptiles.py -- power of 16_ends.py for squamates with the exact code, before the real contrast is computed. Only the missing-data pattern and positions of the real regions are used."""
import os, sys; os.environ["MINP"] = "12"; sys.argv = ["x", "NONE:1"]; import regions as G, pandas as pd, numpy as np, warnings; warnings.filterwarnings("ignore"); src = open(G.H + "/16_ends.py").read(); exec(open(G.H + "/08_axes.py").read().split("for g, k in (")[0]); rng = np.random.default_rng(1)
W, p, ch = C6.load("squamates"); W = W[W.notna().mean(axis=1) > .5]; z = covs("squamates", 1).reindex(W.columns); e = (z.pos < .15).values; n, m = W.shape; nan = W.isna().values; M = W.median().values
g0 = W.columns.str.split("|").str[0]; ref = W.notna().mean(axis=1).idxmax(); q = p[p.species == ref].set_index("gene"); chrom = pd.Series(q.chrom.reindex(g0).values).fillna("x").astype(object).to_numpy(dtype=str); mid = np.nan_to_num(q["mid"].reindex(g0).values); K = np.where(chrom[:, None] == chrom[None], np.exp(-np.abs(mid[:, None] - mid[None]) / 6e6), 0.) * .5 + .5 * np.eye(m); Lk = np.linalg.cholesky(K + 1e-8 * np.eye(m))
def tree():
    V = np.zeros((n, n)); g = [[i] for i in range(n)]; t = 0.                      # random coalescent tree scaled to depth 1
    H = np.zeros((n, n)); k = n
    while k > 1:
        t += rng.exponential(2 / (k * (k - 1))); a, b = sorted(rng.choice(k, 2, replace=False)); H[np.ix_(g[a], g[b])] = H[np.ix_(g[b], g[a])] = t; g[a] = g[a] + g[b]; g.pop(b); k -= 1
    return 1 - H / t
orig = C6.load; res = {}
for target, lam in (("none", 0.), ("weak (mammal-like)", .22), ("strong (fish-like)", .42)):
    hit, val = 0, []
    for r in range(40):
        L = np.linalg.cholesky(tree() + 1e-6 * np.eye(n)); X = L @ rng.normal(size=(n, m)) @ Lk.T + lam * (L @ rng.normal(size=n))[:, None] * np.where(e, 1., -e.mean() / (1 - e.mean())) ; D = pd.DataFrame(np.where(nan, np.nan, M * np.exp(.25 * X)), W.index, W.columns); C6.load = lambda g, D=D: (D, p, ch)
        R = rel0(D)[1]; C = np.nan_to_num(R.corr(min_periods=12).values)
        if r == 0 and target == "none":
            an = list(g0); Mx = p[p.species.isin(W.index)].pivot_table(index="species", columns="gene", values="chrom", aggfunc="first").reindex(columns=an).values; cod = pd.factorize(Mx.astype(str).ravel())[0].reshape(Mx.shape); ok = pd.notna(Mx); same = np.array([(ok & ok[:, [i]] & (cod == cod[:, [i]])).sum(0) / np.maximum((ok & ok[:, [i]]).sum(0), 1) for i in range(m)]); grp = np.full(m, -1); t = 0
            for i in range(m):
                if grp[i] < 0: grp[(same[i] >= .8) & (grp < 0)] = t; grp[i] = t; t += 1
            Df = same <= .2
        s = lambda a, b: (a @ (C * Df) @ b) / (a @ Df @ b); bs = []
        for _ in range(200): w = np.bincount(rng.integers(0, t, t), minlength=t)[grp].astype(float); bs.append(s(w * e, w * e) - s(w * e, w * ~e))
        val.append(s(1. * e, 1. * e) - s(1. * e, 1. * ~e)); hit += np.percentile(bs, 2.5) > 0
    print(target, "| median contrast %.3f | interval above 0 in %.0f%%" % (np.median(val), 100 * hit / 40), flush=True)
