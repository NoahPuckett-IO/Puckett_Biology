"""89_floor_share.py -- EXPLORATORY. Is the constant share itself a property of assembly error? Same species in two different assemblies (NCBI and Ensembl, plus pig, cattle, dog and duck breeds, and mouse strains when available): the share of shared to regional variance, and the absolute size of both, against pairs of different species."""
import importlib, os, numpy as np, pandas as pd, pairwise as P, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); T80 = importlib.import_module("80_two_sources"); S = P.S; rows = []; B_all = []
def add(kind, name, a, b):
    f = P.pair_frame(a[["chrom", "mid"]], b[["chrom", "mid"]], len(rows))
    if f is None: return
    f = f.assign(pair=len(rows)); s = M85.slopes(f)
    if len(s) < 4: return
    s = M85.standard(s); C = M85.shared(s).iloc[0]; r = f.z - f.groupby("c").z.transform("median"); s2 = (1.4826 * np.median(np.abs(r))) ** 2; sd = np.mean(np.clip(r, *np.percentile(r, [5, 95])) ** 2); rows.append(dict(kind=kind, name=name, C=C, s2=s2, w2=sd, identical=float(np.mean(np.abs(f.z) < .02)), regions=len(f), units=len(s))); B_all.append(s.assign(kind=kind, pair=len(rows)))
N = {}; [N.update(T80.ncbi(g)) for g in ("fishes", "birds", "mammals")]; names = {d[0].replace("_gene_ensembl", ""): d[1] for d in T80.ds}; E = lambda k: T80.ens(k + "_gene_ensembl")
for s in N:
    if T80.key(s) in names:
        e = E(T80.key(s))
        if e is not None and len(e) > 300 and e.chrom.nunique() <= 60:
            ix = N[s].index.intersection(e.index); add("same species, two sources", s, N[s], e)
for a, b in (("sscrofa", "ssusmarc"), ("btaurus", "bihybrid"), ("aplatyrhynchos", "applatyrhynchos"), ("clfamiliaris", "cldingo")):
    x, y = E(a), E(b)
    if x is not None and y is not None: add("breeds", a + "/" + b, x, y)
st_ = [d[0].replace("_gene_ensembl", "") for d in T80.ds if d[2] == "ENSEMBL_MART_MOUSE" and os.path.exists(f"inputs/ensembl/{d[0]}.tsv")]
for a, b in zip(st_[::2], st_[1::2]): add("mouse strains", a + "/" + b, E(a), E(b))
D = pd.DataFrame(rows); D["diff"] = (D.identical < .6) | (D.kind != "same species, two sources"); D.to_csv("tables/floor_share.csv", index=False); A = pd.concat(B_all); print(D[D["diff"]].round(5).to_string())
for lab, q in (("different assemblies, same species", D[D["diff"]]), ("same assembly, two annotations", D[~D["diff"]])):
    ks = q.index + 1; r = S.test(A[A.pair.isin(ks)][["pair", "chrom", "d"]], B=4000); sh = (q.C / q.s2.clip(lower=1e-7)).clip(-3, 5); print(lab, "n", len(q), "| coordination", {a: round(v, 4) for a, v in r.items()}, "| C median %.2e mean(trim) %.2e | regional variance, winsorised: median %.2e" % (q.C.median(), q.C.clip(*np.percentile(q.C, [10, 90])).mean(), q.w2.median()))
Z = pd.read_csv("tables/scaling_pairs.csv"); print(Z.groupby("group").C.apply(lambda x: x.clip(*np.percentile(x, [5, 95])).mean()).apply(lambda v: f"{v:.2e}").to_string())
