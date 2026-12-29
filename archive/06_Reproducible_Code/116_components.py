"""116_components.py -- EXPLORATORY. A. How much of the true shift of a chromosome is shared by the whole genome? Per group, slopes b of chromosomes: Var(b) = shared + chromosome-specific + sampling. Fitted by restricted maximum likelihood with known sampling variances, scale free to differ between species pairs through the pair's regional variance (components expressed per unit of regional variance). Share = shared / (shared + chromosome-specific).
B. Separate class or continuum? Predictive log likelihood on left-out groups for a steady shift, a two-class mixture, and a continuous heavy tail (from 97, 99).
C. Are large shifts clustered on the tree (rates inherited)? Size of a pair's shift against that of the nearest other pair; null: sizes permuted among pairs.
D. Placement against size with chromosome intercepts, other chromosomes for size, assembly contiguity and release year as covariates, and long-read-grade assemblies only."""
import importlib, numpy as np, pandas as pd, scipy.optimize as so, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); T4 = importlib.import_module("114_trait_tests"); S, C6, G = T4.S, T4.C6, T4.G; rng = np.random.default_rng(0); FR = pd.read_pickle("inputs/frames_all.pkl"); NW = {g: pd.read_pickle(f"inputs/frames_{g}.pkl") for g in ("sharks", "reptiles3", "amphibians3", "invertebrates")}
def nll(th, P):
    a, b = np.exp(np.clip(th, -20, 10)); t = 0.
    for x, v, s in P: d = v + b * s; w = 1 / d; W = w.sum(); q = a * s; m = (w @ x); t += .5 * (np.log(d).sum() + np.log1p(q * W) + (w @ (x * x)) - q * m * m / (1 + q * W))
    return t
def comp(F):
    B = M85.slopes(F); r = F.z - F.groupby(["pair", "c"]).z.transform("median"); s2 = r.groupby(F.pair).apply(lambda x: np.mean(np.clip(x, *np.percentile(x, [5, 95])) ** 2)); P = []
    for k, h in B.groupby("pair"):
        if len(h) >= 4 and s2[k] > 1e-4: lo, hi = np.percentile(h.pos, [2, 98]); P.append((h.pos.values, np.maximum(h.v.values, np.median(h.v) * .1), s2[k]))
    return P
def fit(P): r = min((so.minimize(nll, s, args=(P,), method="Nelder-Mead", options=dict(maxiter=600)) for s in ([-2, -2], [-4, -1], [-1, -4])), key=lambda r: r.fun); return np.exp(np.clip(r.x, -20, 10))
if __name__ == "__main__":
    rows = []
    for g, F in {**FR, **NW}.items():
        P = comp(F); a, b = fit(P); bs = []
        for _ in range(60): q = [P[i] for i in rng.integers(0, len(P), len(P))]; x = fit(q); bs.append(x[0] / x.sum())
        n = np.median([len(x[0]) for x in P]); rows.append(dict(group=g, pairs=len(P), shared=a, specific=b, share=a / (a + b), lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), chromosomes=n)); print({k: round(float(v), 3) if not isinstance(v, str) else v for k, v in rows[-1].items()}, flush=True)
    pd.DataFrame(rows).to_csv("tables/components.csv", index=False)
    e = pd.concat([pd.read_csv("tables/episodic.csv"), pd.read_csv("tables/lineages_episodic.csv"), pd.read_csv("tables/episodic_high_quality.csv")]); e["continuum_over_classes"] = e.cv_gain_heavy - e.cv_gain_episodic; print(e[["data", "pairs", "cv_gain_episodic", "cv_gain_heavy", "continuum_over_classes"]].round(2).to_string()); e.to_csv("tables/class_or_continuum.csv", index=False)
    d = pd.read_csv("tables/episodic_pairs_named.csv"); out = []
    for g in ("lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
        tr = S.TREES[g.replace("_new", "")](); p = C6.load(g)[1]; pr = S.disjoint_pairs(tr, sorted(p.species.unique())); q = d[d.group == g].copy(); sz = (np.abs(q.m) / np.sqrt(q.V + q.s2 * .16)).values; names = [pr[k] for k in q.pair]; sp = [a for a, _, _ in names]; V = tr.vcv(sp); t = np.diag(V); D = t[:, None] + t[None] - 2 * V; np.fill_diagonal(D, np.inf); j = D.argmin(1); f = lambda x: st.spearmanr(x, x[j])[0]; o = f(sz); nu = [f(rng.permutation(sz)) for _ in range(4000)]; out.append(dict(group=g, pairs=len(q), rho=o, p=(1 + np.sum(np.array(nu) >= o)) / 4001))
    O = pd.DataFrame(out); O.to_csv("tables/rate_clustering.csv", index=False); print(O.round(3).to_string()); rows = []
    sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).sort_values("contig_n50", ascending=False); sc["k"] = sc.species.str.split().str[:2].str.join("_"); sc = sc.drop_duplicates("k").set_index("k"); sc["year"] = pd.to_datetime(sc.release, errors="coerce").dt.year
    for g in ("lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
        W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; tr = S.TREES[g.replace("_new", "")](); W = W[[s in tr.ix for s in W.index]]; W = W.loc[:, W.notna().mean() > .5]; sp = list(W.index); R, Y, x, l, cl = T4.setup(W, p, ch); V = tr.vcv(sp); V = V / V.max()
        def slope(m):     # chromosome intercepts
            o = np.full(len(R), np.nan)
            for i in range(len(R)):
                ok = np.isfinite(R[i]) & np.isfinite(x) & m
                if ok.sum() < 25: continue
                c = pd.Series(cl[ok]); w = lambda v: v - pd.Series(v).groupby(c.values).transform("mean").values; o[i] = np.linalg.lstsq(np.c_[w(l[ok]), w(x[ok])], w(R[i, ok]), rcond=None)[0][-1]
            return o
        inf = sc.reindex(sp); n5 = np.log10(inf.contig_n50.astype(float).values); yr = inf.year.astype(float).values; keep = {k: [] for k in ("intercepts", "with N50 and year", "N50 of 1 Mb or more")}
        for k in range(16):
            q = rng.permutation(cl.max() + 1)[: (cl.max() + 1) // 2]; m1 = np.isin(cl, q); m2 = (cl >= 0) & ~m1; e1, s2 = slope(m1), T4.size(Y, m2); ok = np.isfinite(e1 + s2); z = lambda v: (v - v[ok].mean())
            be, se, pv = T4.pgls(e1[ok], s2[ok][:, None], V[np.ix_(ok, ok)]); keep["intercepts"].append((be[0], se[0], pv[0])); o2 = ok & np.isfinite(n5 + yr)
            if o2.sum() > 20: be, se, pv = T4.pgls(e1[o2], np.c_[s2, n5 - np.nanmean(n5), (yr - 2022) / 3][o2], V[np.ix_(o2, o2)]); keep["with N50 and year"].append((be[0], se[0], pv[0]))
            o3 = ok & (n5 >= 6)
            if o3.sum() > 20: be, se, pv = T4.pgls(e1[o3], s2[o3][:, None], V[np.ix_(o3, o3)]); keep["N50 of 1 Mb or more"].append((be[0], se[0], pv[0]))
        for k, v in keep.items():
            if v: a = np.median(np.array(v), axis=0); rows.append(dict(group=g, model=k, slope=a[0], se=a[1], p=a[2], n=int({"intercepts": ok, "with N50 and year": o2, "N50 of 1 Mb or more": o3}[k].sum())))
    Q = pd.DataFrame(rows); Q.to_csv("tables/placement_size.csv", index=False); print(Q.pivot_table(index="group", columns="model", values=["slope", "se", "p", "n"], sort=False).round(4).T.to_string())
