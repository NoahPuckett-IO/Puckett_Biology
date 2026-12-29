"""91_spatial_scale.py -- EXPLORATORY. Shared and local change at different spatial scales, from full Ensembl gene maps (10,000-19,000 shared genes per pair instead of some 500).
Prediction written before the run: if the shared shift is one smooth profile along the arm, its variance C does not depend on region length, while regional variance s2 falls as regions get longer. So the share C/s2 should RISE with region length.
Same-species pairs (breeds, mouse strains, i.e. independent assemblies) run through the same thinning give the error floor at the same scale.
Thinning: each shared gene is kept with probability 1/k."""
import species_keys, importlib, json, numpy as np, pandas as pd, pairwise as P, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); T80 = importlib.import_module("80_two_sources"); S = P.S; G = S.G; KS = (1, 3, 10, 30, 100)
sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); sc["key"] = [species_keys.key(s) for s in sc.species]; lin = {k: str(l).split(";") for k, l in zip(sc.key, sc.lineage)}
names = [d[0].replace("_gene_ensembl", "") for d in T80.ds if d[2] == "ENSEMBL_MART_ENSEMBL"]; E = {}
for n in names:
    if n in lin and n not in T80.breeds:
        e = T80.ens(n + "_gene_ensembl")
        if e is not None and len(e) > 3000 and e.chrom.nunique() <= 60: E[n] = e
pr = [(a, b, "between species") for a, b, _ in P.taxonomy_pairs({k: lin[k] for k in E})]; e_ = lambda k: T80.ens(k + "_gene_ensembl"); st_ = [d[0].replace("_gene_ensembl", "") for d in T80.ds if d[2] == "ENSEMBL_MART_MOUSE"]
pr += [(a, b, "same species") for a, b in (("sscrofa", "ssusmarc"), ("btaurus", "bihybrid"), ("aplatyrhynchos", "applatyrhynchos"), ("clfamiliaris", "cldingo"))] + [(a, b, "same species") for a, b in zip(st_[::2], st_[1::2])]
cls = lambda k: next((g for t, g in (("Mammalia", "mammals"), ("Aves", "birds"), ("Actinopter", "fishes"), ("Amphibia", "amphibians"), ("Sauropsida", "reptiles")) if any(t in x for x in lin.get(k, []))), "other"); rng = np.random.default_rng(0); rows, un = [], []
for i, (a, b, kind) in enumerate(pr):
    x, y = E.get(a, None), E.get(b, None); x = e_(a) if x is None else x; y = e_(b) if y is None else y
    if x is None or y is None: continue
    ix = x.index.intersection(y.index); r = rng.random(len(ix))
    for k in KS:
        j = ix[r < 1 / k]; f = P.pair_frame(x.loc[j, ["chrom", "mid"]], y.loc[j, ["chrom", "mid"]], i)
        if f is None: continue
        B = M85.slopes(f)
        if len(B) < 4: continue
        B = M85.standard(B); z = f.z - f.groupby("c").z.transform("median"); w = z.clip(*np.percentile(z, [5, 95])); rows.append(dict(pair=i, a=a, b=b, kind=kind, group=cls(a) if kind == "between species" else "same species", k=k, regions=len(f), units=len(B), kb=np.exp(f.ll.median()) / 1e3, C=M85.shared(B).iloc[0], s2=(1.4826 * np.median(np.abs(z))) ** 2, w2=np.mean(w ** 2), noise=B.v.median())); un.append(B.assign(k=k, kind=kind))
D = pd.DataFrame(rows); D.to_csv("tables/spatial_scale_pairs.csv", index=False); U = pd.concat(un); t = lambda x: x.clip(*np.percentile(x, [5, 95])).mean(); out = []
print("pairs:", D.drop_duplicates("pair").groupby("group").size().to_dict())
keep = D.groupby("pair").k.nunique() >= 4; D4 = D[D.pair.isin(keep.index[keep])]      # the same pairs at k = 1 to 30
for kind in ("between species", "same species"):
    for k in KS:
        h = D4[(D4.kind == kind) & (D4.k == k)]
        if len(h) < 4: continue
        q = S.test(U[(U.kind == kind) & (U.k == k) & U.pair.isin(h.pair)][["pair", "chrom", "d"]], B=3000); bs = [t(h.C.sample(len(h), replace=True, random_state=s)) for s in range(1000)]; out.append(dict(kind=kind, k=k, pairs=len(h), regions=h.regions.median(), kb=h.kb.median(), C=t(h.C), C_lo=np.percentile(bs, 2.5), C_hi=np.percentile(bs, 97.5), w2=t(h.w2), share=t(h.C) / t(h.w2), coordination=q["coordination"], lo=q["lo"], hi=q["hi"], p=q["p"]))
O = pd.DataFrame(out); O.to_csv("tables/spatial_scale.csv", index=False); print(O.round(5).to_string()); print(D4[D4.k.isin([1, 30])].groupby(["group", "k"]).agg(pairs=("pair", "size"), kb=("kb", "median"), C=("C", t), w2=("w2", t)).round(5).to_string())
for g, h in D4[(D4.k == 3) & (D4.kind == "between species")].groupby("group"):
    if len(h) >= 4: q = S.test(U[(U.k == 3) & U.pair.isin(h.pair)][["pair", "chrom", "d"]], B=3000); print("k = 3,", g, {a: round(v, 4) for a, v in q.items()})
# paired test within pairs: does C change with scale?
p = D4.pivot_table(index=["kind", "pair"], columns="k", values=["C", "w2"]).loc["between species"]; import scipy.stats as ss
for v in ("C", "w2"): print(v, "ratio of trimmed means, k = 30 against k = 1: %.2f" % (t(p[v][30].dropna()) / t(p[v][1].dropna())), "Wilcoxon p %.4g" % ss.wilcoxon(p[v][30], p[v][1], nan_policy="omit").pvalue)
