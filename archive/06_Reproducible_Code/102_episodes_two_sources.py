"""102_episodes_two_sources.py -- EXPLORATORY. Are the shared shifts of single species pairs the same when measured from NCBI and from Ensembl? All species pairs of 91 whose two species are both in the NCBI gene tables. 'same' = share of regions with nearly identical length in the two sources (below 0.6: different assembly)."""
import importlib, glob, numpy as np, pandas as pd, vert, species_keys, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); E = importlib.import_module("97_episodic"); M85 = E.M85; P, G = M85.P, M85.G; T80 = importlib.import_module("80_two_sources"); sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); nm = dict(zip(sc.taxid.astype(int), sc.species)); N = {}
for g in ("fishes", "birds", "mammals"):
    for s, d in T80.ncbi(g).items(): N.setdefault(species_keys.key(s), d)
for f in glob.glob(G.R0 + "/data/genes/*.tsv.gz") + glob.glob("inputs/genes_new/*_new.genes.tsv.gz") + glob.glob("inputs/genes_lineages/*_all.tsv.gz"):
    for t, d in vert.load_genes(f).items():
        k = species_keys.key(nm.get(t, "")); d = d.rename(columns={"acc": "chrom"})[["chrom", "mid"]]; d = d[~d.index.duplicated()]
        if k and (k not in N or len(d) > len(N[k])): N[k] = d
q = pd.read_csv("tables/spatial_scale_pairs.csv"); q = q[q.kind == "between species"].drop_duplicates("pair"); rows = []
for r in q.itertuples():
    if r.a not in N or r.b not in N: continue
    e = [T80.ens(s + "_gene_ensembl") for s in (r.a, r.b)]; n = [N[s].copy() for s in (r.a, r.b)]
    for d in n: d.index = d.index.str.upper()
    n = [d[~d.index.duplicated()] for d in n]; ident = []
    for x, y in zip(n, e): f = P.pair_frame(x, y[["chrom", "mid"]], 0); ident.append(np.nan if f is None else np.mean(np.abs(f.z) < .02))
    out = []
    for x, y in (n, e):
        f = P.pair_frame(x[["chrom", "mid"]], y[["chrom", "mid"]], 0); s = E.summarise(f, "x") if f is not None and len(M85.slopes(f)) >= 4 else []; out.append(s[0] if s else None)
    if None in out: continue
    rows.append(dict(a=r.a, b=r.b, group=r.group, same_a=ident[0], same_b=ident[1], ncbi=out[0]["m"], ncbi_se=out[0]["V"] ** .5, ensembl=out[1]["m"], ensembl_se=out[1]["V"] ** .5))
D = pd.DataFrame(rows).merge(pd.read_csv("tables/episodic_pairs_ensembl.csv")[["a", "b", "post"]], on=["a", "b"], how="left"); D.to_csv("tables/episodes_two_sources.csv", index=False); print(D.sort_values("post", ascending=False).round(3).to_string()); x, y = D.ncbi.values, D.ensembl.values; print("pairs", len(D), "| same sign %d | correlation through the origin %.2f" % (np.sum(x * y > 0), np.sum(x * y) / np.sqrt(np.sum(x ** 2) * np.sum(y ** 2))), "| rank, sign-symmetric %.2f" % st.spearmanr(np.r_[x, -x], np.r_[y, -y])[0])
