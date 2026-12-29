"""152_dense_terminal.py -- EXPLORATORY, after 148. In the dense Ensembl maps (frames built exactly as in 134), does the shared shift between species live in the outer zone of chromosomes or along the whole chromosome? And do two assemblies of ONE species show any shared shift in the outer zone, where assembly completeness differs most?
Agreement across chromosomes (50_shift.test on 85_precision slopes): all regions; outer 5% dropped; outer 10% dropped; outer 25% only."""
import importlib, numpy as np, pandas as pd, pairwise as P, species_keys, warnings; warnings.filterwarnings("ignore"); T80 = importlib.import_module("80_two_sources"); M85 = importlib.import_module("85_precision"); S = importlib.import_module("50_shift"); G = P.S.G
sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); sc["key"] = [species_keys.key(s) for s in sc.species]; lin = {k: str(l).split(";") for k, l in zip(sc.key, sc.lineage)}; names = [d[0].replace("_gene_ensembl", "") for d in T80.ds if d[2] == "ENSEMBL_MART_ENSEMBL"]; E = {}
for n in names:
    if n in lin and n not in T80.breeds:
        e = T80.ens(n + "_gene_ensembl")
        if e is not None and len(e) > 3000 and e.chrom.nunique() <= 60: E[n] = e
st_ = [d[0].replace("_gene_ensembl", "") for d in T80.ds if d[2] == "ENSEMBL_MART_MOUSE"]; e_ = lambda k: T80.ens(k + "_gene_ensembl")
pr = [(a, b, "between species") for a, b, _ in P.taxonomy_pairs({k: lin[k] for k in E})] + [(a, b, "same species") for a, b in (("sscrofa", "ssusmarc"), ("btaurus", "bihybrid"), ("aplatyrhynchos", "applatyrhynchos"), ("clfamiliaris", "cldingo"))] + [(a, b, "same species") for a, b in zip(st_[::2], st_[1::2])]; FR = {"between species": [], "same species": []}
for k, (a, b, kind) in enumerate(pr):
    x, y = e_(a), e_(b)
    if x is None or y is None: continue
    f = lambda e: (e.drop_duplicates("gene").set_index("gene") if "gene" in e else e[~e.index.duplicated()])[["chrom", "mid"]]; F = P.pair_frame(f(x), f(y), k)
    if F is not None and F.groupby("c").size().ge(40).sum() >= 4: FR[kind].append(F[F.groupby("c").z.transform("size") >= 40])
out = []
for kind, L in FR.items():
    F = pd.concat(L)
    for lab, m in (("all", F.u >= 0), ("drop outer 5%", F.u >= .05), ("drop outer 10%", F.u >= .10), ("outer 25% only", F.u < .25)):
        B = M85.slopes(F[m]); B = B[B.groupby("pair").pos.transform("size") >= 4]; r = S.test(B.rename(columns={"pos": "d", "c": "chrom"})[["pair", "chrom", "d"]], B=10000, seed=1) if len(B) else {}
        out.append(dict(kind=kind, regions=lab, **r)); print(kind, lab, {k: round(v, 4) for k, v in r.items()}, flush=True)
pd.DataFrame(out).to_csv("tables/dense_terminal.csv", index=False)
