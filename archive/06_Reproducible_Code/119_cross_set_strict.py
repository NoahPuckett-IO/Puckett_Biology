"""119_cross_set_strict.py MODE -- runs FROZEN_PLAN_CROSS_SET_STRICT.md. MODE design prints counts only."""
import importlib, sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); T4 = importlib.import_module("114_trait_tests"); T = T4.T; S, C6, G = T4.S, T4.C6, T4.G; T80 = importlib.import_module("80_two_sources"); rng = np.random.default_rng(20261221); rows, ctl = [], []
def load(g, ref):
    W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; tr = S.TREES[g.replace("_new", "")](); W = W[[s in tr.ix for s in W.index]]; W = W.loc[:, W.notna().mean() > .5]; pos, L, K = S.layout(W, p); R = G.relative(W); l = R[2].values; R = R[1].clip(*np.nanpercentile(R[1].values, [2, 98])).values; a = [c.split("|")[0].upper() for c in W.columns]; b = [c.split("|")[1].upper() for c in W.columns]; ca, cb = ref.chrom.reindex(a).values, ref.chrom.reindex(b).values; cl = np.where(pd.notna(ca) & (ca == cb), ca, None); return list(W.index), R, 1 - 2 * np.nanmean(pos, axis=0), l, cl, tr
def index(R, x, l, m, cl):
    """slope and its error (jackknife over reference chromosomes)"""
    E, se = np.full(len(R), np.nan), np.full(len(R), np.nan)
    for i in range(len(R)):
        ok = np.isfinite(R[i]) & np.isfinite(x) & m
        if ok.sum() < 20: continue
        M = np.c_[np.ones(ok.sum()), l[ok] - l[ok].mean(), x[ok]]; y = R[i, ok]; k = cl[ok]; f = lambda q: np.linalg.lstsq(M[q], y[q], rcond=None)[0][-1]; E[i] = f(np.ones(len(y), bool)); u = pd.unique(k); J = np.array([f(k != c) for c in u]); se[i] = np.sqrt((len(u) - 1) / len(u) * np.sum((J - J.mean()) ** 2))
    return E, se
for lab, g, r in (("Y1", "fishes", "olatipes"), ("Y2", "birds", "ggallus"), ("Y3", "mammals", "hsapiens")):
    ref = T80.ens(r + "_gene_ensembl"); ref = ref[ref.groupby("chrom").gene.transform("size") > 100] if "gene" in ref else ref[ref.groupby("chrom").mid.transform("size") > 100]; s1, R1, x1, l1, c1, tr = load(g, ref); s2, R2, x2, l2, c2, _ = load(g + "_new", ref); k = [i for i, s in enumerate(s2) if s not in set(s1)]; s2, R2 = [s2[i] for i in k], R2[k]; ch = sorted({c for c in np.r_[c1, c2] if c is not None}); print(lab, g, "species", len(s1), len(s2), "regions placed", sum(c is not None for c in c1), sum(c is not None for c in c2), "reference chromosomes", len(ch), flush=True)
    if sys.argv[1] != "open": continue
    V = tr.vcv(s1 + s2); V = V / V.max(); n = len(s1); V11, V21 = V[:n, :n], V[n:, :n]; Z = rng.standard_normal((1000, n))
    def go(x1, x2, null=True):
        O, N, pr, ob = [], [], [], []
        for _ in range(40):
            A = set(rng.permutation(ch)[: len(ch) // 2]); m1 = np.array([c in A for c in c1]); m2 = np.array([c is not None and c not in A for c in c2]); E1, e1 = index(R1, x1, l1, m1, c1); E2, _ = index(R2, x2, l2, m2, c2); a, b = np.isfinite(E1), np.isfinite(E2)
            if a.sum() < 20 or b.sum() < 20: continue
            Va, Vb = V11[np.ix_(a, a)], V21[np.ix_(b, a)]; th, _ = T.fit("BM", E1[a], e1[a], Va); v = np.exp(th[0]); C = v * Va + np.diag(e1[a] ** 2 + 1e-10); I = np.linalg.inv(C); o = np.ones(a.sum()); w = o @ I / (o @ I @ o); K = v * Vb @ I; P = lambda Y: (Y @ w)[:, None] + (Y - (Y @ w)[:, None]) @ K.T; cr = lambda Q: ((Q - Q.mean(1, keepdims=True)) @ (E2[b] - E2[b].mean())) / np.sqrt(((Q - Q.mean(1, keepdims=True)) ** 2).sum(1) * np.sum((E2[b] - E2[b].mean()) ** 2) + 1e-30); q = P(E1[a][None]); O.append(cr(q)[0])
            if null: N.append(cr(P(Z[:, a] @ np.linalg.cholesky(C).T)))
        return np.mean(O), (np.mean(N, axis=0) if null else None), len(O)
    o, nu, k = go(x1, x2); rows.append(dict(test=lab, group=g, splits=k, r=o, p=(1 + np.sum(nu >= o)) / 1001, null_sd=nu.std(), null_95=np.percentile(nu, 95))); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in rows[-1].items()}, flush=True); z = [go(rng.permutation(x1), rng.permutation(x2), False)[0] for _ in range(5)]; ctl.append(dict(group=g, shuffled_mean=np.mean(z), shuffled_sd=np.std(z))); print("   shuffled positions:", np.round(z, 3), flush=True)
if rows: R = pd.DataFrame(rows).merge(pd.DataFrame(ctl)); q = R.p.sort_values(); h = np.maximum.accumulate([min(1, (3 - i) * x) for i, x in enumerate(q)]); R["holm"] = pd.Series(h, index=q.index); R.to_csv("tables/cross_set_strict.csv", index=False); print(R[["test", "r", "p", "holm"]].to_string())
