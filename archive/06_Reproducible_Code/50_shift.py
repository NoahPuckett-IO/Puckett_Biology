"""50_shift.py -- normalisation-free test of cross-chromosome coordination by position. EXPLORATORY.

For a pair of species and one chromosome: d = mean log length ratio of END regions minus mean log length ratio of MIDDLE regions on that chromosome.
 - species size cancels inside the chromosome: no genome-wide denominator, no centring;
 - different chromosomes use disjoint regions, so their d values share no data.
Under independent change, d values of different chromosomes are uncorrelated over species pairs. Coordination C = (sum over chromosome pairs of d_c d_c') scaled like a correlation.
Species pairs are disjoint in the tree (no shared branches), so they are phylogenetically independent under any branch-additive process.
Null: flip the sign of each chromosome's d at random in every species pair (exact, because the direction of a species pair is arbitrary and chromosomes are independent under the null)."""
import sys, json, regions as G, pandas as pd, numpy as np
import importlib; C6 = importlib.import_module("06_coherence")
def disjoint_pairs(T, sp):
    """greedy: repeatedly take the two closest remaining species whose connecting path shares no branch with earlier pairs (cherries of the pruned tree)"""
    sp = [s for s in sp if s in T.ix]; V = T.vcv(sp); t = np.diag(V); D = t[:, None] + t[None] - 2 * V; np.fill_diagonal(D, np.inf); par = T.p; used = set(); out = []
    def path(a, b):
        A = []; i = T.ix[a]
        while i != -1: A.append(i); i = par[i]
        S = {x: k for k, x in enumerate(A)}; B = []; i = T.ix[b]
        while i not in S: B.append(i); i = par[i]
        return set(A[:S[i]]) | set(B)
    for k in np.argsort(D, axis=None):
        i, j = divmod(k, len(sp))
        if not np.isfinite(D[i, j]) or i >= j: continue
        e = path(sp[i], sp[j])
        if e & used: continue
        used |= e; out.append((sp[i], sp[j], D[i, j] / 2))
    return out
def layout(W, p):
    """per species: chromosome code and relative position (0 at an end, .5 in the centre) of each region's midpoint, from all anchor genes"""
    q = p[p.species.isin(W.index)]; e = q.groupby(["species", "chrom"]).mid.agg(["min", "max", "size"]); q = q.join(e, on=["species", "chrom"]); L = (q["max"] - q["min"]).clip(lower=1); q = q.assign(u=(q.mid - q["min"]) / L, L=L); P = {c: q.pivot_table(index="species", columns="gene", values=c, aggfunc="first").reindex(W.index) for c in ("u", "L")}; K = q.pivot_table(index="species", columns="gene", values="chrom", aggfunc="first").reindex(W.index)
    a = [c.split("|")[0] for c in W.columns]; b = [c.split("|")[1] for c in W.columns]; u = (P["u"].reindex(columns=a).values + P["u"].reindex(columns=b).values) / 2; return np.minimum(u, 1 - u), P["L"].reindex(columns=a).values, K.reindex(columns=a).values
def shifts(W, pos, chrom, pairs, end=.15, mid=.3, mn=2):
    ix = {s: i for i, s in enumerate(W.index)}; lw = np.log(W.values); rows = []
    for k, (a, b, t) in enumerate(pairs):
        i, j = ix[a], ix[b]; z = lw[j] - lw[i]; ok = np.isfinite(z); c = pd.Series(chrom[i].astype(object)); same = ok & pd.notna(c).values; u = (pos[i] + pos[j]) / 2
        # a chromosome counts when its regions lie on one chromosome in both species
        g = pd.DataFrame(dict(c=c, d=pd.Series(chrom[j].astype(object)), z=z, u=u, ok=same)); g = g[g.ok & g.d.notna()]; maj = g.groupby("c").d.agg(lambda x: x.mode()[0]); g = g[g.d == g.c.map(maj)]; far = np.abs(np.abs(pos[i] - pos[j])) 
        for n, h in g.groupby("c"):
            e, m = h.z[h.u < end], h.z[h.u >= mid]
            if len(e) >= mn and len(m) >= mn: rows.append((k, n, np.median(e) - np.median(m), len(e), len(m), t))
    return pd.DataFrame(rows, columns="pair chrom d ne nm time".split())
def coord(D, w=None):
    """ratio of cross-chromosome covariance to variance of d, pooled over pairs; pairs standardised by their own root mean square so that no pair dominates"""
    num = den = 0.
    for _, h in D.groupby("pair"):
        x = h.d.values
        if len(x) < 4: continue
        r = np.mean(x ** 2)
        if r == 0: continue
        n = len(x); num += (x.sum() ** 2 - (x ** 2).sum()) / (n - 1) / r; den += n
    return num / den
def test(D, B=2000, seed=0):
    rng = np.random.default_rng(seed); g = [h.d.values for _, h in D.groupby("pair") if len(h) >= 4]; g = [x / np.sqrt(np.mean(x ** 2)) for x in g if np.any(x)]; N = sum(map(len, g)); f = lambda G_: sum((x.sum() ** 2 - (x ** 2).sum()) / (len(x) - 1) for x in G_) / N; o = f(g); z = np.array([f([x * rng.choice([-1, 1], len(x)) for x in g]) for _ in range(B)]); per = np.array([(x.sum() ** 2 - (x ** 2).sum()) / (len(x) - 1) for x in g]); n = np.array([len(x) for x in g]); bs = [per[k].sum() / n[k].sum() for k in rng.integers(0, len(g), (2000, len(g)))]
    return dict(pairs=len(g), chromosomes=float(n.mean()), coordination=float(o), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)), p=float((1 + (z >= o).sum()) / (B + 1)), null_sd=float(z.std()))
TREES = dict(lep=G.lep_tree, fishes=lambda: G.simple_tree("fish_tree.tre"), birds=lambda: G.simple_tree("bird_tree.tre"), mammals=G.mammal_tree)
if __name__ == "__main__":
    out = []
    for g in sys.argv[1:] or ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"]:
        W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; T = TREES[g.replace("_new", "")](); pr = disjoint_pairs(T, list(W.index)); pos, L, K = layout(W, p); D = shifts(W, pos, K, pr); D["group"] = g; r = dict(group=g, **test(D)); out.append(r); D.to_csv(f"{G.H}/tables/shift_{g}.csv", index=False); print({a: (round(b, 4) if isinstance(b, float) else b) for a, b in r.items()}, flush=True)
    pd.DataFrame(out).to_csv(G.H + "/tables/shift_coordination.csv", index=False)
