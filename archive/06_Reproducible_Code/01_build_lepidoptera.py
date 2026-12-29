"""01_build_lepidoptera.py -- conserved gene-to-gene regions in Lepidoptera from the published BUSCO tables of Wright et al. 2024."""
import io, tarfile, regions as G, pandas as pd, numpy as np
rows = []
with tarfile.open(G.R0 + "/data/wright2024/busco.tar.gz") as t:
    for m in t:
        n = m.name.split("/")[-1]
        if not n.endswith(".tsv") or n.startswith("._"): continue
        d = pd.read_csv(io.BytesIO(t.extractfile(m).read()), sep="\t", comment="#", header=None, usecols=range(6), names="gene status chrom start end strand".split()); d = d[d.status == "Complete"].drop_duplicates("gene", keep=False); d["species"] = n[:-4]; d["mid"] = (d.start + d.end) / 2; rows.append(d[["species", "gene", "chrom", "mid", "start", "end"]])
p = pd.concat(rows); tr = G.lep_tree(); p = p[p.species.isin(tr.ix)]; nsp = p.species.nunique(); f = p.groupby("gene").species.nunique(); p = p[p.gene.isin(f[f >= .9 * nsp].index)]; print("species", nsp, "anchor genes", p.gene.nunique())
r = G.adjacency(p); W = r.pivot_table(index="species", columns="region", values="length", aggfunc="first"); ch = G.chains(W.columns); print("regions", W.shape[1], "median length %.0f kb" % (np.nanmedian(W.values) / 1e3), "runs", len(ch), "longest", max(map(len, ch)))
mer = pd.read_csv(G.H + "/inputs/merian_odb10.tsv", sep="\t", header=None).iloc[:, [0, 2]]; mer.columns = ["gene", "merian"]; mer = mer.set_index("gene").merian
W.to_pickle(G.H + "/inputs/lep_regions.pkl"); pd.to_pickle(dict(chains=ch, merian=mer.to_dict()), G.H + "/inputs/lep_chains.pkl"); p.to_pickle(G.H + "/inputs/lep_positions.pkl")
