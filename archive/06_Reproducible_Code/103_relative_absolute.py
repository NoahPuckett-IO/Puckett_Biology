"""103_relative_absolute.py -- EXPLORATORY. Does the shared shift depend on RELATIVE position (share of the chromosome) or ABSOLUTE distance from the tip (base pairs)?
Why it matters: a profile in relative position multiplies every chromosome by the same factor, so relative chromosome sizes stay as they are without any regulation. A profile in absolute distance changes small chromosomes more.
For each species pair, region changes (centred in each chromosome, adjusted for region length) are summarised in 10 equal-count classes of relative position, or of absolute distance. Each chromosome is predicted from the other chromosomes' class means. Score: share of variance explained out of sample, R2 (can be negative). Second test: the summed shared change predicted for small against large chromosomes."""
import importlib, numpy as np, pandas as pd, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); T80 = importlib.import_module("80_two_sources"); P = M85.P
def prep(f):
    f = f[f.groupby("c").z.transform("size") >= 8].copy(); f["r"] = f.z.clip(*np.percentile(f.z, [2, 98])); f["r"] -= f.groupby("c").r.transform("mean"); l = f.ll - f.groupby("c").ll.transform("mean"); f["r"] -= l * np.dot(l, f.r) / max(np.dot(l, l), 1e-9); return f
def loco(f, v, nb=10):
    b = pd.qcut(f[v].rank(method="first"), nb, labels=False).values; c = pd.factorize(f.c)[0]; n = c.max() + 1; S = np.zeros((n, nb)); N = np.zeros((n, nb)); np.add.at(S, (c, b), f.r.values); np.add.at(N, (c, b), 1); T, M = S.sum(0), N.sum(0); m = (T - S) / np.maximum(M - N, 1); m = m * (M - N) / (M - N + 20); pr = m[c, b]; pr = pr - pd.Series(pr).groupby(c).transform("mean").values; return 1 - np.sum((f.r - pr) ** 2) / np.sum(f.r ** 2)
rows = []
def one(tag, name, f):
    if f is None or (f.groupby("c").size() >= 8).sum() < 6: return
    f = prep(f)
    if f.c.nunique() < 6: return
    a, b = loco(f, "u"), loco(f, "bp"); rows.append(dict(data=tag, pair=name, regions=len(f), relative=a, absolute=b))
q = pd.read_csv("tables/episodic_pairs_ensembl.csv"); q = q[q.kind == "between species"]
for r in q.itertuples(): x, y = T80.ens(r.a + "_gene_ensembl"), T80.ens(r.b + "_gene_ensembl"); one("Ensembl full maps", f"{r.a}/{r.b}", P.pair_frame(x[["chrom", "mid"]], y[["chrom", "mid"]], 0))
for g, F in pd.read_pickle("inputs/frames_all.pkl").items():
    for k, f in F.groupby("pair"): one(g, k, f)
D = pd.DataFrame(rows); D.to_csv("tables/relative_absolute_pairs.csv", index=False); D["d"] = D.relative - D.absolute
def line(h): w = st.wilcoxon(h.d) if len(h) > 5 else None; return pd.Series(dict(pairs=len(h), relative=h.relative.mean(), absolute=h.absolute.mean(), relative_better=np.mean(h.d > 0), p=w.pvalue if w else np.nan))
Z = D.groupby("data").apply(line); good = D[np.maximum(D.relative, D.absolute) > .02]; Z.loc["all pairs"] = line(D); Z.loc["pairs with a predictable shift (R2 above 2% by either)"] = line(good); Z.to_csv("tables/relative_absolute.csv"); print(Z.round(4).to_string()); print(D[D.data == "Ensembl full maps"].sort_values("relative", ascending=False).head(8).round(3).to_string())
