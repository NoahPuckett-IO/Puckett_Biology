"""84_recombination.py -- EXPLORATORY mechanism test in flowering plants. Recombination maps: Brazier & Glemin 2022 (cleaned Marey maps, MIT licence, GitHub). Gene positions: NCBI.
Hypothesis (recombination drives DNA loss): where crossovers moved toward chromosome ends, ends should have SHRUNK relative to middles: negative link between change in end recombination and the position shift.
Recombination at ends is measured in GENE ORDER, not base pairs: share of the genetic map that falls in the outer quarter of genes at each end. Otherwise a longer region would automatically look less recombining."""
import importlib, numpy as np, pandas as pd, scipy.stats as st, pairwise as P, vert, re, os, warnings; warnings.filterwarnings("ignore"); S = P.S; G = S.G; X = importlib.import_module("52_shift_axes"); rng = np.random.default_rng(0)
B_ = os.environ.get("BRAZIER", G.R0 + "/data/brazier/repo/data-cleaned/marey_maps"); m = pd.concat([pd.read_csv(f"{B_}/{f}", sep="\t", dtype={"map": str, "set": str}) for f in sorted(os.listdir(B_)) if f != "AllMaps.txt"]); m = m[m.vld.astype(str).str.upper() == "TRUE"].dropna(subset=["phys", "gen"]); m["sp"] = m["set"].str.split("_").str[:2].str.join(" ")
s = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); s = s[(s.kingdom == "Viridiplantae") & s.assembly.str.startswith("GCF")]; s["b"] = s.species.str.split().str[:2].str.join(" "); s = s[s.b.isin(m.sp)].drop_duplicates("b"); lin = {int(t): str(l).split(";") for t, l in zip(s.taxid, s.lineage)}; nm = dict(zip(s.taxid.astype(int), s.b)); genes = {t: d for t, d in vert.load_genes("inputs/genes_new/plants_all.tsv.gz").items() if t in lin}
num = lambda x: re.sub(r"^(chr(omosome)?|lg|gm|bv|ca|sl|st|cc|vv)?_?0*", "", str(x).lower())
def rec(t):
    """per chromosome: logit of the genetic-map share in the outer quarter of genes at each end"""
    d = genes[t]; mm = m[m.sp == nm[t]]; out = {}; mm = mm[mm["set"] == mm["set"].value_counts().index[0]]
    for acc, h in d.groupby("acc"):
        k = num(h.chr.iloc[0]); q = mm[mm["map"].map(num) == k]
        if len(h) < 12 or len(q) < 15: continue
        u = np.sort(((h.mid - h.mid.min()) / (h.mid.max() - h.mid.min())).values); x = (q.phys - q.phys.min()) / (q.phys.max() - q.phys.min()); o = np.argsort(x.values); x, g = x.values[o], q.gen.values[o]
        if st.spearmanr(x, g)[0] < 0: g = -g
        g = np.maximum.accumulate(g); g = (g - g[0]) / (g[-1] - g[0] + 1e-9); rank = lambda f: np.interp(f, np.arange(len(u)) / (len(u) - 1), u); share = np.interp(rank(.25), x, g) + 1 - np.interp(rank(.75), x, g); share = np.clip(share, .02, .98); out[acc] = np.log(share / (1 - share))
    return out
R = {t: rec(t) for t in genes}; R = {t: r for t, r in R.items() if len(r) >= 4}; print("species with usable maps", len(R), [nm[t] for t in R]); pr = P.taxonomy_pairs({t: lin[t] for t in R}); rows = []
p = {t: d.rename(columns={"acc": "chrom"})[["chrom", "mid"]] for t, d in genes.items()}
for k, (a, b, _) in enumerate(pr):
    f = P.pair_frame(p[a], p[b], k)
    if f is None: continue
    maj = f.groupby("c").d.first(); z = X.slopes(f)
    for q in z.itertuples():
        if q.chrom in R[a] and maj[q.chrom] in R[b]: rows.append(dict(pair=k, a=nm[a], b=nm[b], chrom=q.chrom, shift=q.pos, n=q.n, dR=R[b][maj[q.chrom]] - R[a][q.chrom], RA=R[a][q.chrom], RB=R[b][maj[q.chrom]]))
D = pd.DataFrame(rows); D.to_csv("tables/recombination_units.csv", index=False); print("pairs", D.pair.nunique(), "chromosome units", len(D)); M = D.groupby("pair").agg(a=("a", "first"), b=("b", "first"), shift=("shift", "mean"), dR=("dR", "mean"), n=("shift", "size")); print(M.round(3).to_string())
D["s"] = D["shift"].clip(*np.percentile(D["shift"], [5, 95])); 
def coef(x, y): return np.sum(x * y) / np.sqrt(np.sum(x ** 2) * np.sum(y ** 2))          # through zero: pair direction is arbitrary
w = D.assign(x=D.dR / np.sqrt(D.groupby("pair").dR.transform(lambda v: np.mean(v ** 2))), y=D.s / np.sqrt(D.groupby("pair").s.transform(lambda v: np.mean(v ** 2)))); o = coef(w.x, w.y); ks = w.pair.unique(); nul = []
for _ in range(5000): f = dict(zip(ks, rng.choice([-1, 1], len(ks)))); nul.append(coef(w.x * w.pair.map(f), w.y))
bs = [coef(*[np.concatenate([w[w.pair == k][c].values for k in smp]) for c in ("x", "y")]) for smp in (rng.choice(ks, len(ks)) for _ in range(1000))]; print("all units, r through zero %.3f (%.3f to %.3f), two-sided P by flipping whole pairs %.3f" % (o, *np.percentile(bs, [2.5, 97.5]), np.mean(np.abs(nul) >= abs(o))))
wi = w.assign(x=w.x - w.groupby("pair").x.transform("mean"), y=w.y - w.groupby("pair").y.transform("mean")); print("within pairs, between chromosomes: r %.3f n %d" % (np.corrcoef(wi.x, wi.y)[0, 1], len(wi))); print("pair means: r through zero %.3f n %d" % (coef(M.dR, M["shift"]), len(M)))
pd.DataFrame([dict(units=len(D), pairs=len(M), r=o, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p=np.mean(np.abs(nul) >= abs(o)), within=np.corrcoef(wi.x, wi.y)[0, 1], means=coef(M.dR, M["shift"]))]).to_csv("tables/recombination_test.csv", index=False)
