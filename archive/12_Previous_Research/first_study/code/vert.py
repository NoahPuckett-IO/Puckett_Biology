"""vert.py -- homology-resolved chromosome comparison from same-symbol genes."""
import numpy as np, pandas as pd


def load_genes(path):
    g = pd.read_csv(path, sep="\t", header=None, names="taxid gid sym chr acc start end strand".split(), dtype=str)
    g["start"] = pd.to_numeric(g.start, errors="coerce")
    g["end"] = pd.to_numeric(g.end, errors="coerce")
    g = g.dropna(subset=["start", "end"])
    g = g[g.acc.fillna("").str.startswith("NC_") & ~g.chr.fillna("").isin(["", "Un", "MT"]) & ~g.chr.fillna("").str.contains(r"\|")]
    g["taxid"] = g.taxid.astype(int)
    g["mid"] = (g.start + g.end) / 2
    n = g.groupby(["taxid", "sym"]).gid.transform("nunique")
    g = g[n == 1].drop_duplicates(["taxid", "sym"])          # single-copy placements only
    return {t: d.set_index("sym") for t, d in g.groupby("taxid")}


def homologues(A, B, min_genes=4, frac=0.8):
    """1:1 homologous chromosomes: >= frac of the shared genes of each go to the other."""
    ix = A.index.intersection(B.index)
    M = pd.crosstab(A.loc[ix, "acc"].values, B.loc[ix, "acc"].values)
    out = []
    for a in M.index:
        b = M.loc[a].idxmax()
        k = M.loc[a, b]
        if k >= min_genes and k >= frac * M.loc[a].sum() and k >= frac * M[b].sum():
            out.append((a, b, int(k)))
    return out, len(ix)
