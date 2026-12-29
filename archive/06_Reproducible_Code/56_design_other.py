"""56_design_other.py -- counts only: how many species pairs and chromosome units would amphibians, turtles and crocodiles, cartilaginous fishes and four insect orders give in pairwise.py? Prints no estimate."""
import os, glob, pandas as pd, numpy as np, pairwise as P, importlib, warnings; warnings.filterwarnings("ignore"); G = P.S.G; X = importlib.import_module("52_shift_axes"); import vert
s = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); lin = {int(t): str(l).split(";") for t, l in zip(s.taxid, s.lineage)}; nm = dict(zip(s.taxid.astype(int), s.species)); sp2 = {str(v).replace(" ", "_"): k for k, v in nm.items()}
for f in sorted(glob.glob(G.R0 + "/data/genes/*.tsv*")):
    try: g = vert.load_genes(f)
    except Exception as e: print(f, type(e).__name__); continue
    g = {t: d.rename(columns={"acc": "chrom"})[["chrom", "mid"]] for t, d in g.items() if t in lin}; cls = s[s.taxid.isin(g)].groupby("class").size().to_dict(); p = pd.concat([d.reset_index().rename(columns={"sym": "gene"}).assign(species=t) for t, d in g.items()]) if g else None
    if p is None: continue
    pr = P.taxonomy_pairs({t: lin[t] for t in g}); F = P.frames(p, [(a, b, np.nan) for a, b, _ in pr]); n = F.groupby(["pair", "c"]).size(); n = n[n >= 8]; u = n.groupby("pair").size(); print(os.path.basename(f), cls, "species", len(g), "pairs", len(pr), "usable", (u >= 4).sum(), "units", int(u[u >= 4].sum()))
for o in ("coleoptera", "diptera", "hymenoptera"):
    p = pd.read_pickle(f"inputs/{o}_positions.pkl"); sp = [x for x in p.species.unique()]; key = {x: (x if x in lin else sp2.get(str(x).replace(" ", "_")) or (int(x) if str(x).isdigit() else None)) for x in sp}; print(o, "unmatched", sum(v is None for v in key.values())); pr = P.taxonomy_pairs({x: lin[k] for x, k in key.items() if k in lin}); F = P.frames(p, [(a, b, np.nan) for a, b, _ in pr]); n = F.groupby(["pair", "c"]).size(); n = n[n >= 8]; u = n.groupby("pair").size(); print("  species", len(sp), "pairs", len(pr), "usable", (u >= 4).sum(), "units", int(u[u >= 4].sum()))
