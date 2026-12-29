"""pairwise.py -- the normalisation-free coordination test for any set of genomes: one pair of related species at a time, no tree file, no species mean, no region mean.
Regions: neighbouring shared single-copy genes in species A that are also neighbours in species B. A chromosome unit: the regions lying on one chromosome of A and its main partner chromosome in B.
Per unit: regress log length ratio on (centred) log length and on end-ness; keep both slopes. Units share no data. Test by flipping each unit's sign within species pairs (50_shift.test)."""
import numpy as np, pandas as pd, importlib
S = importlib.import_module("50_shift")
def taxonomy_pairs(lin):
    """lin: dict species -> list of taxa, root to genus. Bottom-up matching with at most ONE pair per taxonomic node; a node with three or more free species passes none upward, because its inner order is unknown. Pairs then share no branch if the taxa are monophyletic."""
    tree = {}
    for s, l in lin.items():
        d = tree
        for x in l: d = d.setdefault(x, {})
        d.setdefault("_sp", []).append(s)
    out = []
    def up(d, depth):
        free = list(d.get("_sp", []))
        for k, v in d.items():
            if k != "_sp":
                r = up(v, depth + 1)
                if r is not None: free.append(r)
        free.sort()
        if len(free) == 1: return free[0]
        if len(free) >= 2: out.append((free[0], free[1], depth))
        return None
    up(tree, 0); return out
def pair_frame(a, b, k=0, t=np.nan, mingene=40):
    """a, b: tables indexed by gene with columns chrom, mid (single-copy genes only)"""
    ix = a.index.intersection(b.index); a, b = a.loc[ix].copy(), b.loc[ix].copy()
    if len(ix) < mingene: return None
    for q in (a, b):
        e = q.groupby("chrom").mid.agg(["min", "max", "size"]); q["L"] = q.chrom.map(e["max"] - e["min"]).clip(lower=1).values; q["u"] = (q.mid - q.chrom.map(e["min"]).values) / q.L; q.sort_values(["chrom", "mid"], inplace=True); q["rk"] = np.arange(len(q))
    b = b.copy(); rb = b.rk.reindex(a.index).values; cb = b.chrom.reindex(a.index).values; mb = b.mid.reindex(a.index).values; ub = b.u.reindex(a.index).values; Lb = b.L.reindex(a.index).values; i = np.arange(len(a) - 1); ok = (a.chrom.values[i] == a.chrom.values[i + 1]) & (cb[i] == cb[i + 1]) & (np.abs(rb[i] - rb[i + 1]) == 1); i = i[ok]
    la = np.maximum(a.mid.values[i + 1] - a.mid.values[i], 1.); lb = np.maximum(np.abs(mb[i + 1] - mb[i]), 1.); f = lambda u: np.minimum((u[i] + u[i + 1]) / 2, 1 - (u[i] + u[i + 1]) / 2); ua, uB = f(a.u.values), f(ub); g = pd.DataFrame(dict(pair=k, c=a.chrom.values[i], d=cb[i], z=np.log(lb) - np.log(la), u=(ua + uB) / 2, bp=(np.log10(np.maximum(ua * a.L.values[i], 1e4)) + np.log10(np.maximum(uB * Lb[i], 1e4))) / 2, ll=(np.log(la) + np.log(lb)) / 2, time=t)); g = g[(la >= 1000) & (lb >= 1000)]
    if not len(g): return None
    maj = g.groupby("c").d.agg(lambda x: x.mode()[0]); return g[g.d == g.c.map(maj)]
def frames(p, pairs):
    G_ = {s: x.drop_duplicates("gene").set_index("gene")[["chrom", "mid"]] for s, x in p.groupby("species")}; r = [pair_frame(G_[a], G_[b], k, t) for k, (a, b, t) in enumerate(pairs) if a in G_ and b in G_]; return pd.concat([x for x in r if x is not None])
