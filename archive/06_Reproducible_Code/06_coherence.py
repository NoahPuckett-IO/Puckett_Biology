"""06_coherence.py GROUP... -- is size change shared along a whole chromosome? correlation against separation, and the variance ratio."""
import sys, json, regions as G, pandas as pd, numpy as np
MINP = int(__import__("os").environ.get("MINP", 20))      # species needed per pair of regions; 20 in every frozen test
def load(g):
    W = pd.read_pickle(f"{G.H}/inputs/{g}_regions.pkl"); p = pd.read_pickle(f"{G.H}/inputs/{g}_positions.pkl"); d = pd.read_pickle(f"{G.H}/inputs/{g}_chains.pkl"); return W, p, d["chains"]
def analyse(g, far=.01, B=1000, verbose=True, k=1, W=None, p=None, ch=None, min_n=30):
    if W is None: W, p, ch = load(g)
    W = W[W.notna().mean(axis=1) > .5]
    if k > 1: X = G.blocks(W, ch, k); first = {c: ch[c[0]][c[1]].split("|")[0] for c in X.columns}
    else: X = W; first = {c: c.split("|")[0] for c in W.columns}
    X = X.loc[:, X.notna().sum() >= min(min_n, .5 * len(X))]; S, R, c = G.relative(X); cols = list(X.columns); anchor = [first[q] for q in cols]
    P = p[p.species.isin(X.index)].pivot_table(index="species", columns="gene", values="mid", aggfunc="first").reindex(columns=anchor).values; codes = p[p.species.isin(X.index)].assign(q=lambda a: pd.factorize(a.species + a.chrom)[0] + 1.).pivot_table(index="species", columns="gene", values="q", aggfunc="first").reindex(columns=anchor).values
    n = len(cols); same = np.full((n, n), np.nan); sep = np.full((n, n), np.nan)
    gs = p[p.species.isin(X.index)].groupby(["species", "chrom"]).mid.max().groupby("species").sum().reindex(X.index).values
    for i in range(n):
        ok = np.isfinite(P) & np.isfinite(P[:, [i]]); eq = ok & (codes == codes[:, [i]]); same[i] = eq.sum(0) / np.maximum(ok.sum(0), 1); d = np.where(eq, np.abs(P - P[:, [i]]) / gs[:, None], np.nan)
        with np.errstate(all="ignore"): sep[i] = np.nanmedian(d, 0) if n < 1500 else np.nanmedian(d, 0)
    C = R.cov(min_periods=MINP).values; sd = np.sqrt(np.diag(C)); r = C / sd / sd[:, None]; w = np.exp(c.values); w = w / w.sum(); iu = np.triu(np.ones((n, n), bool), 1); syn = same >= .8
    grp = np.full(n, -1); q = 0                                        # consensus chromosomes: connected sets of syntenic regions
    for i in range(n):
        if grp[i] < 0:
            st = [i]; grp[i] = q
            while st:
                a = st.pop()
                for b in np.flatnonzero(syn[a] & (grp < 0)): grp[b] = q; st.append(b)
            q += 1
    nb = np.zeros((n, n), bool); idx = {c_: i for i, c_ in enumerate(cols)}
    if k == 1:
        for run in ch:
            z = [idx[x] for x in run if x in idx]
            for a, b in zip(run, run[1:]):
                if a in idx and b in idx: nb[min(idx[a], idx[b]), max(idx[a], idx[b])] = True
    else:
        for (j, i0), i in idx.items():
            if (j, i0 + k) in idx: b = idx[(j, i0 + k)]; nb[min(i, b), max(i, b)] = True
    F = syn & (sep > far); Lc = syn & ~F; np.fill_diagonal(Lc, True); C0 = np.nan_to_num(C); ww = np.outer(w, w) * C0; rng = np.random.default_rng(0); gi = [np.flatnonzero(grp == a) for a in range(q)]
    part = np.array([[ww[np.ix_(a, a)][Lc[np.ix_(a, a)]].sum(), ww[np.ix_(a, a)][F[np.ix_(a, a)]].sum(), np.nansum(r[np.ix_(a, a)][F[np.ix_(a, a)] & iu[np.ix_(a, a)]]), (F[np.ix_(a, a)] & iu[np.ix_(a, a)] & np.isfinite(r[np.ix_(a, a)])).sum(), np.nansum(r[np.ix_(a, a)][nb[np.ix_(a, a)]]), (nb[np.ix_(a, a)] & np.isfinite(r[np.ix_(a, a)])).sum()] for a in gi])
    f = lambda m: (1 + m[:, 1].sum() / m[:, 0].sum(), m[:, 2].sum() / max(m[:, 3].sum(), 1), m[:, 4].sum() / max(m[:, 5].sum(), 1)); e = f(part); bs = np.array([f(part[rng.integers(0, q, q)]) for _ in range(B)]); ci = np.percentile(bs, [2.5, 97.5], axis=0); curve = []
    edges = [0, .001, .002, .004, .007, .01, .015, .02, .03, .05]
    for lo, hi in zip(edges, edges[1:]):
        m = iu & syn & (sep > lo) & (sep <= hi) & np.isfinite(r)
        if m.sum() >= 15: curve.append(dict(group=g, lo=lo, hi=hi, sep=float(np.median(sep[m])), r=float(r[m].mean()), n=int(m.sum())))
    m = iu & (same <= .2) & np.isfinite(r); curve.append(dict(group=g, lo=None, hi=None, sep=None, r=float(r[m].mean()), n=int(m.sum())))
    out = dict(group=g, k=k, species=len(X), regions=n, chromosomes=int(sum(len(a) > 1 for a in gi)), genome_Mb=float(np.median(gs) / 1e6), VR=e[0], VR_ci=ci[:, 0].tolist(), r_far=e[1], r_far_ci=ci[:, 1].tolist(), r_neighbour=e[2], r_neighbour_ci=ci[:, 2].tolist(), r_other=curve[-1]["r"], far_pairs=int(part[:, 3].sum())); return out, curve
if __name__ == "__main__":
    O, K = [], []
    for a in sys.argv[1:]: g, k = a.split(":"); o, c = analyse(g, k=int(k)); O.append(o); K += [dict(x, k=int(k)) for x in c]; print({q: (round(v, 3) if isinstance(v, float) else [round(z, 3) for z in v] if isinstance(v, list) else v) for q, v in o.items()}, flush=True)
    X = "" if MINP == 20 else f"_min{MINP}"; t = "_".join(sorted({a.split(":")[0] for a in sys.argv[1:]})); json.dump(O, open(f"{G.H}/tables/coherence_{t}{X}.json", "w"), indent=1); pd.DataFrame(K).to_csv(f"{G.H}/tables/coherence_curve_{t}{X}.csv", index=False)
