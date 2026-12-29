"""04_build_vertebrates.py -- conserved gene-to-gene regions in fishes, birds and mammals from NCBI Gene positions of ~800 same-symbol genes (drawn at random in the first study)."""
import sys, regions as G, pandas as pd, numpy as np; sys.path.insert(0, G.R0 + "/code"); import vert as VT
s = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid").set_index("taxid").species.str.replace(" ", "_").str.split("_").str[:2].str.join("_")
TR = dict(fishes=G.simple_tree("fish_tree.tre"), birds=G.simple_tree("bird_tree.tre"), mammals=G.mammal_tree())
for g, t in TR.items():
    gg = VT.load_genes(f"{G.R0}/data/genes/{g}.genes.tsv.gz"); rows = []
    for k, d in gg.items():
        if k in s.index and s[k] in t.ix: rows.append(pd.DataFrame(dict(species=s[k], gene=d.index.values, chrom=d.acc.values, mid=d.mid.values)))
    p = pd.concat(rows).drop_duplicates(["species", "gene"]); n = p.species.nunique(); f = p.groupby("gene").species.nunique(); p = p[p.gene.isin(f[f >= .7 * n].index)]; r = G.adjacency(p); W = r.pivot_table(index="species", columns="region", values="length", aggfunc="first"); ch = G.chains(W.columns); W.to_pickle(f"{G.H}/inputs/{g}_regions.pkl"); pd.to_pickle(dict(chains=ch), f"{G.H}/inputs/{g}_chains.pkl"); p.to_pickle(f"{G.H}/inputs/{g}_positions.pkl")
    V = t.vcv(list(W.index)); print(g, "with genes", len(gg), "on tree", n, "anchors", p.gene.nunique(), "regions", W.shape[1], "runs", len(ch), "root age %.0f" % np.diag(V).mean())
