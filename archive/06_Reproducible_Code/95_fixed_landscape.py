"""95_fixed_landscape.py -- EXPLORATORY. How much of the shared shift follows from the simplest existing theory: one fixed landscape of where DNA is gained, and one activity per lineage?
Under it, the shared position shift of a species pair is beta x growth, with one beta per group of animals or plants. Growth g = median log length ratio of the pair's regions. The regression goes through the origin because swapping the two species flips both signs.
beta is estimated WITHOUT the pair it is applied to (leave one pair out), so the part explained is out of sample: 1 - sum(C of residual shifts)/sum(C). C = precision-weighted mean product of shifts of different chromosomes (85).
Control: growth values reassigned among pairs at random."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); S = M85.S; FR = pd.read_pickle("inputs/frames_all.pkl"); rng = np.random.default_rng(0); rows, pts = [], []
def wC(x, w): return (np.dot(w, x) ** 2 - np.dot(w ** 2, x ** 2)) / (w.sum() ** 2 - np.sum(w ** 2))
def analyse(L, g):
    """L: list of (shift, weight) per pair; g: growth per pair"""
    m = np.array([np.dot(w, x) / w.sum() for x, w in L]); V = np.array([1 / w.sum() for _, w in L]); C0 = np.array([wC(x, w) for x, w in L]); a = 1 / (V + max(np.median(C0), 0) + 1e-6); sxy, sxx = a * m * g, a * g * g; b = (sxy.sum() - sxy) / np.maximum(sxx.sum() - sxx, 1e-12); C1 = np.array([wC(x - bi * gi, w) for (x, w), bi, gi in zip(L, b, g)]); s = 1 / (np.array([np.mean(x ** 2) for x, _ in L]) + 1e-9); return sxy.sum() / sxx.sum(), C0, C1, s, m
for g_, F in FR.items():
    B = M85.standard(M85.slopes(F)); gr = F.groupby("pair").z.median(); L, G, K = [], [], []
    for k, h in B.groupby("pair"): w = 1 / (h.v + np.median(h.v) * .1 + (1.4826 * np.median(np.abs(h.pos))) ** 2).values; L.append((h.pos.values, w)); G.append(gr[k]); K.append(k)
    G = np.array(G); b, C0, C1, s, m = analyse(L, G); e = lambda c1: 1 - np.sum(s * c1) / np.sum(s * C0); ex = e(C1); nul = np.array([e(analyse(L, (G * rng.choice([-1, 1], len(G)))[rng.permutation(len(G))])[2]) for _ in range(1000)]); i = rng.integers(0, len(G), (2000, len(G))); bs = 1 - (s * C1)[i].sum(1) / np.where((s * C0)[i].sum(1) > 0, (s * C0)[i].sum(1), np.nan)
    sg = np.sign(G); rho = pd.Series(m * sg).corr(pd.Series(np.abs(G)), method="spearman"); same = np.mean(m * sg > 0)
    rows.append(dict(group=g_, pairs=len(G), beta=b, coordination_before=np.sum(s * C0) / len(G), after=np.sum(s * C1) / len(G), explained=ex, lo=np.nanpercentile(bs, 2.5), hi=np.nanpercentile(bs, 97.5), p=(1 + np.sum(nul >= ex)) / 1001, ends_grow_with_genome=same)); pts += [dict(group=g_, pair=k, growth=g, shift=x, C=c) for k, g, x, c in zip(K, G, m, C0)]
R = pd.DataFrame(rows); R.to_csv("tables/fixed_landscape.csv", index=False); P = pd.DataFrame(pts); P.to_csv("tables/fixed_landscape_pairs.csv", index=False); print(R.round(4).to_string())
w = R.coordination_before.clip(lower=0) * R.pairs; print("explained, pooled over groups and weighted by coordination: %.3f" % (np.sum(w * R.explained) / w.sum()))
