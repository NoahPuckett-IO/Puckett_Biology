"""81_gene_bodies.py -- EXPLORATORY. An independent measurement of the same shift: the length of GENES (mostly introns) instead of the stretches between gene midpoints.
1. Do gene-length shifts coincide across chromosomes?  2. Does the shift of the GAPS between genes on one chromosome go with the GENE-LENGTH shift on OTHER chromosomes? Gaps and genes on different chromosomes share no measured base pair.
Gap = distance from the end of one gene to the start of the next (overlaps dropped). Same species pairs, slopes and sign flips as before."""
import importlib, numpy as np, pandas as pd, pairwise as P, vert, warnings; warnings.filterwarnings("ignore"); S = P.S; G = S.G; X = importlib.import_module("52_shift_axes"); T80 = importlib.import_module("80_two_sources"); R = G.R0 + "/data/genes/"; H = "inputs/genes_new/"
sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); lin = {int(t): str(l).split(";") for t, l in zip(sc.taxid, sc.lineage)}; nm = {int(t): s.replace(" ", "_") for t, s in zip(sc.taxid, sc.species)}
def frames(a, b, k, mn=40):
    ix = a.index.intersection(b.index)
    if len(ix) < mn: return None, None
    a, b = a.loc[ix].copy(), b.loc[ix].copy()
    for q in (a, b): e = q.groupby("acc").mid.agg(["min", "max"]); L = (q.acc.map(e["max"]) - q.acc.map(e["min"])).clip(lower=1).values; u = (q.mid.values - q.acc.map(e["min"]).values) / L; q["u"] = np.minimum(u, 1 - u); q["L"] = L; q["gl"] = q.end - q.start + 1; q.sort_values(["acc", "mid"], inplace=True); q["rk"] = np.arange(len(q))
    B = b.reindex(a.index); g = pd.DataFrame(dict(pair=k, c=a.acc.values, d=B.acc.values, z=np.log(B.gl.values / a.gl.values), u=(a.u.values + B.u.values) / 2, ll=(np.log(a.gl.values) + np.log(B.gl.values)) / 2)); g["bp"] = np.log10(np.maximum(g.u * (a.L.values + B.L.values) / 2, 1e4)); g = g[(a.gl.values >= 300) & (B.gl.values >= 300)]
    i = np.arange(len(a) - 1); v = lambda q, c: q[c].values; ok = (v(a, "acc")[i] == v(a, "acc")[i + 1]) & (v(B, "acc")[i] == v(B, "acc")[i + 1]) & (np.abs(v(B, "rk")[i] - v(B, "rk")[i + 1]) == 1); i = i[ok]; ga = v(a, "start")[i + 1] - v(a, "end")[i]; s1, e1, s2, e2 = v(B, "start")[i], v(B, "end")[i], v(B, "start")[i + 1], v(B, "end")[i + 1]; gb = np.maximum(s2 - e1, s1 - e2); r = pd.DataFrame(dict(pair=k, c=v(a, "acc")[i], d=v(B, "acc")[i], za=ga, zb=gb, u=(v(a, "u")[i] + v(a, "u")[i + 1] + v(B, "u")[i] + v(B, "u")[i + 1]) / 4)); r = r[(ga >= 500) & (gb >= 500)]; r["z"] = np.log(r.zb / r.za); r["ll"] = (np.log(r.za) + np.log(r.zb)) / 2; r["bp"] = np.log10(np.maximum(r.u * 1e7, 1e4))
    out = []
    for f in (g, r):
        if not len(f): return None, None
        m = f.groupby("c").d.agg(lambda x: x.mode()[0]); out.append(f[f.d == f.c.map(m)])
    return out
def load(files):
    g = {}
    for f in files: g.update(vert.load_genes(f))
    return {t: d for t, d in g.items()}
SETS = dict(fishes=([R + "fishes.genes.tsv.gz"], "fishes"), fishes_new=([H + "fishes_new.genes.tsv.gz"], "fishes"), birds=([R + "birds.genes.tsv.gz"], "birds"), birds_new=([H + "birds_new.genes.tsv.gz"], "birds"), mammals=([R + "mammals.genes.tsv.gz"], "mammals"), mammals_new=([H + "mammals_new.genes.tsv.gz"], "mammals"), squamates=([R + "squamates.genes.tsv.gz"], None), amphibians=([R + "amphibians.genes.tsv.gz"], None), insects=([H + "insects.genes.tsv"], None), plants=([H + "plants_all.tsv.gz"], None))
if __name__ == "__main__":
    rows = []
    for g, (fs, tree) in SETS.items():
        D = load(fs); D = {t: d for t, d in D.items() if t in lin}
        if tree: T = S.TREES[tree](); by = {nm[t]: t for t in D}; pr = [(by[a], by[b]) for a, b, _ in S.disjoint_pairs(T, sorted(by))]
        else: pr = [(a, b) for a, b, _ in P.taxonomy_pairs({t: lin[t] for t in D})]
        GB, GA = [], []
        for k, (a, b) in enumerate(pr):
            x, y = frames(D[a], D[b], k)
            if x is not None: GB.append(x); GA.append(y)
        gb, ga = X.slopes(pd.concat(GB)), X.slopes(pd.concat(GA)); gb.assign(group=g).to_csv(f"tables/genebody_{g}.csv", index=False); r = dict(group=g, pairs=len(GB)); txt = []
        for lab, B in (("genes", gb), ("gaps", ga)): q = S.test(B.rename(columns={"pos": "d"})[["pair", "chrom", "d"]], B=2000); r.update({lab: q["coordination"], lab + "_lo": q["lo"], lab + "_hi": q["hi"], lab + "_p": q["p"], lab + "_units": len(B), lab + "_pairs": q["pairs"]}); txt.append(f"{lab} {q['coordination']:.3f} ({q['lo']:.3f},{q['hi']:.3f}) p{q['p']:.4f}")
        j = gb.set_index(["pair", "chrom"]).pos.to_frame("x").join(ga.set_index(["pair", "chrom"]).pos.rename("y"), how="inner"); L = [(h.x.values, h.y.values) for _, h in j.groupby(level=0) if len(h) >= 4]; q = T80.ctest(L, B=2000); r.update(cross=q["coordination"], cross_lo=q["lo"], cross_hi=q["hi"], cross_p=q["p"], cross_pairs=q["pairs"]); same = np.median([np.corrcoef(a, b)[0, 1] for a, b in L]); r["same_chrom_r"] = same; rows.append(r); print(f"{g:12s}", " | ".join(txt), f"| genes x gaps, different chromosomes {q['coordination']:.3f} ({q['lo']:.3f},{q['hi']:.3f}) p{q['p']:.4f} n{q['pairs']} | same-chromosome r {same:.2f}", flush=True)
    pd.DataFrame(rows).to_csv("tables/gene_bodies.csv", index=False)
