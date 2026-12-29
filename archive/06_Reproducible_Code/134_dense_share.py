"""134_dense_share.py -- the two estimates of 130 and 133 in dense Ensembl maps (thousands of regions per pair), where sampling noise is small. (A) Shared part without any noise model, for wider and wider blocks and gaps between the two halves of a chromosome: if correlated neighbours matter, the share must rise with the gap and then level off. (B) Sign agreement between chromosomes for pairs of species and for two assemblies of ONE species: the control for a common technical bias."""
import importlib, sys, numpy as np, pandas as pd, pairwise as P, species_keys, warnings; warnings.filterwarnings("ignore"); T80 = importlib.import_module("80_two_sources"); N = importlib.import_module("130_noise_free_share"); Q = importlib.import_module("133_specifications"); G = P.S.G; rng = np.random.default_rng(0)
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
rows = []
for kind, L in FR.items():
    s, n = Q.signs(pd.concat([Q.units(F, "line", "share", True, 8, False) for F in L])); r = dict(kind=kind, pairs=len(s), agreement=s.mean(), p=Q.pnull(s.mean(), n)); rows.append(r); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in r.items()}, flush=True)
pd.DataFrame(rows).to_csv("tables/sign_agreement_dense.csv", index=False)
def halves(y, l, x, B, gap, off):      # gap = number of regions left out at the start of each block
    i = np.arange(len(y)); return [(((i + off) // B) % 2 == h) & (((i + off) % B) >= gap) for h in (0, 1)]
N.halves = halves; pre = N.prep(pd.concat(FR["between species"])); rows = []
for B, g in ((1, 0), (3, 0), (5, 1), (8, 3), (12, 6), (20, 10), (30, 15)):
    out = []
    for k, s, L in pre:
        R = []
        for off in range(0, B, max(1, B // 5)):
            b, w = [], []
            for y, l, x in L:
                m = halves(y, l, x, B, g, off)
                if min(q.sum() for q in m) < 8 or min(x[q].std() for q in m) < .1: continue
                u = [N.sl(y[q], l[q], x[q]) for q in m]; b.append([u[0][0], u[1][0]]); w.append(1 / ((u[0][1] + u[1][1]) / 2 + N.TAU))
            if len(b) < 4: continue
            b = np.array(b) / np.sqrt(s); w = np.array(w) / sum(w); m = b.mean(1); W = np.outer(w, w); np.fill_diagonal(W, 0); R.append(((W * np.outer(m, m)).sum() / W.sum(), (w * b[:, 0] * b[:, 1]).sum()))
        if R: out.append(np.mean(R, 0))
    O = np.array(out); f = lambda q: O[q, 0].sum() / O[q, 1].sum(); t = np.abs(O[:, 1]).clip(np.median(np.abs(O[:, 1]))); f2 = lambda q: (O[q, 0] / t[q]).sum() / (O[q, 1] / t[q]).sum(); bs = np.array([(f(q), f2(q)) for q in rng.integers(0, len(O), (2000, len(O)))]); r = dict(block=B, gap=g, pairs=len(O), share=f(slice(None)), lo=np.percentile(bs[:, 0], 2.5), hi=np.percentile(bs[:, 0], 97.5), share_scaled=f2(slice(None)), lo2=np.percentile(bs[:, 1], 2.5), hi2=np.percentile(bs[:, 1], 97.5), shared_var=O[:, 0].mean(), total_var=O[:, 1].mean()); rows.append(r); print({a: round(float(b), 3) for a, b in r.items()}, flush=True)
pd.DataFrame(rows).to_csv("tables/dense_share.csv", index=False)
