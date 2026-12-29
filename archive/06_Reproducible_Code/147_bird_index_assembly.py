"""147_bird_index_assembly.py -- EXPLORATORY, after 146. Could the bird placement index itself be assembly completeness at chromosome ends?
Per species (alignments to chicken): placement index = slope of relative window size on closeness to the end (as in 141); terminal fragmentation = mean log(fills+1) in the end windows minus the centre window; also the index from the interior windows only (u = 1/4, 1/2, 3/4).
1 index against terminal fragmentation (Pearson; species permuted).  2 inheritance (W4 machinery, 124_core) of the index after removing fragmentation by phylogenetic regression, and of the interior-only index.  3 interior-only index against the gene-based index (141's comparison)."""
import importlib, numpy as np, pandas as pd, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); N = N2.N; I = importlib.import_module("124_core"); rng = np.random.default_rng(11); out = []
D = pd.read_csv("tables/nets_species_windows.csv.gz"); D = D[D.code.isin(N.BIRDS)]; D["w"] = D.chrom + "_" + D.u.astype(str)
F = pd.DataFrame([dict(code=a, chrom=c, u=u, fills=int((X.level == 1).sum())) for a in N.BIRDS for c, s, u, tr, X in pd.read_pickle(f"inputs/nets/{a}.pkl") if not tr and len(X)]); F["lf"] = np.log(F.fills + 1)
term = F.groupby("code").apply(lambda h: h[h.u.isin([0., 1.])].lf.mean() - h[h.u == .5].lf.mean(), include_groups=False)
W = D.pivot(index="code", columns="w", values="size"); W = W.loc[W.notna().mean(1) > .6, W.notna().mean() > .6]; Y = W.sub(W.mean(1), axis=0); Y = Y - Y.mean(); u = np.array([float(c.split("_")[1]) for c in W.columns]); x = 2 * np.abs(u - .5)
def idx(m): return pd.Series([np.polyfit(x[m & np.isfinite(y)], y[m & np.isfinite(y)], 1)[0] for y in Y.values], index=W.index)
full, inner = idx(np.ones(len(x), bool)), idx((u > .1) & (u < .9)); t = term.reindex(W.index)
for lab, v in (("index", full), ("interior-only index", inner)):
    r = np.corrcoef(v, t)[0, 1]; nu = [np.corrcoef(v, rng.permutation(t.values))[0, 1] for _ in range(10000)]; out.append(dict(what=f"{lab} against terminal fragmentation", r=r, p=(1 + np.sum(np.abs(nu) >= abs(r))) / 10001)); print(out[-1])
T, nm, _ = N2.birdpairs(); V = T.vcv([nm[a] for a in W.index]); V = V / V.max()
def inh(e, R=4000, B=1):
    e = e - e.mean(); K = I.loo(V, e)[0]; o = np.corrcoef(K @ e, e)[0, 1]; P0 = np.array([rng.permutation(len(e)) for _ in range(R)]); nu = [np.corrcoef(K @ e[p], e[p])[0, 1] for p in P0]
    return o, (1 + np.sum(np.array(nu) >= o)) / (R + 1)
res = I.gls(full.values, t.values, V)
for lab, v in (("index, terminal fragmentation removed (phylogenetic regression)", res), ("interior-only index", inner.values)): o, p = inh(np.asarray(v, float)); out.append(dict(what=f"relatives predict the {lab}", r=o, p=p)); print(out[-1])
print("note: inheritance here uses the whole index, not disjoint chromosome halves as W4 did")
G = pd.read_csv("tables/nets_vs_genes_species.csv"); back = {N2.ALIAS.get(v, v): k for k, v in N.BIRDS.items()}; G["code"] = G.species.map(back)
for g, h in G.groupby("group"): v = inner.reindex(h.code).values; k = np.isfinite(v); out.append(dict(what=f"interior-only alignment index against gene-based index, {g}", r=np.corrcoef(v[k], h.gene_index.values[k])[0, 1], n=int(k.sum()))); print(out[-1])
pd.DataFrame(out).to_csv("tables/bird_index_assembly.csv", index=False)
