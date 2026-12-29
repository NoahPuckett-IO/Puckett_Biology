"""157_gc_windows.py -- closes (as far as local data allow) the GC-window gap left open by the second and third audits. Exploratory, written after the bird outcome was known.
Question: is coordinated loss at chicken chromosome ends a by-product of GC-rich end sequence (often missing or collapsed in bird assemblies)?
GC proxy: mean gene GC (Ensembl chicken, GRCg7b; percentage_gene_gc_content, gene body) of genes whose midpoint lies within 0.5 Mb (and, as a check, 1 Mb) of each window centre, placed by RELATIVE position because the nets use galGal6. No network.
Tests: (a) GC of each window position, (b) per chromosome, GC shift = slope of window GC on closeness to an end (as 132 shifts); across chromosomes, correlation of the GC shift with the mean loss shift after each pair is oriented so that its own mean loss shift is positive (permutation of chromosomes, 10,000); (c) W2 after regressing the GC shift out per pair, compared with the same after regressing out randomly permuted GC shifts (1,000), because regression alone changes the statistic; (d) the same for the high-coordinate end contrast.
Writes tables/gc_windows.csv and tables/gc_window_values.csv."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); S = N2.S; rng = np.random.default_rng(157); out = []
R = lambda **k: (out.append(k), print({a: (round(float(b), 4) if isinstance(b, (float, np.floating)) else b) for a, b in k.items()}, flush=True))
G = pd.read_csv("inputs/ensembl/ggallus_gene_ensembl.tsv", sep="\t").merge(pd.read_csv("inputs/ensembl_gc/ggallus.tsv", sep="\t"), on="ensembl_gene_id").dropna(subset=["percentage_gene_gc_content"])
G["mid"] = (G.start_position + G.end_position) / 2; Q = pd.read_csv("tables/nets_pair_windows.csv.gz"); Q = Q[~Q.control]; chroms = sorted(Q.chrom.unique(), key=lambda c: int(c[3:])); rows = []
for half in (0.5e6, 1e6):
    for c in chroms:
        g = G[G.chromosome_name.astype(str) == c[3:]]; L = g.end_position.max()
        for u in (0., .25, .5, .75, 1.):
            ctr = min(max(u * L, 0.5e6), L - 0.5e6); h = g[np.abs(g.mid - ctr) <= half]; rows.append(dict(half=half, chrom=c, u=u, gc=h.percentage_gene_gc_content.mean(), genes=len(h)))
V = pd.DataFrame(rows); V.to_csv("tables/gc_window_values.csv", index=False)
for half, v in V.groupby("half"):
    P = v.pivot(index="chrom", columns="u", values="gc"); R(test=f"(a) window GC, +/-{half/1e6:g} Mb", gc_low_end=P[0.].mean(), gc_quarter=P[.25].mean(), gc_centre=P[.5].mean(), gc_three_quarter=P[.75].mean(), gc_high_end=P[1.].mean(), high_minus_centre_positive=int((P[1.] > P[.5]).sum()), low_minus_centre_positive=int((P[0.] > P[.5]).sum()), chromosomes=len(P), median_genes=v.genes.median())
gs = {}
for c, h in V[V.half == 0.5e6].groupby("chrom"): x = 2 * np.abs(h.u.values - .5); gs[c] = np.polyfit(x - x.mean(), h.gc.values, 1)[0]
gs = pd.Series(gs); ghi = V[V.half == 0.5e6].pivot(index="chrom", columns="u", values="gc"); ghi = ghi[1.] - ghi[.5]
B = N2.shifts(Q, "loss"); B["z"] = B.d / B.groupby("pair").d.transform(lambda s: np.sqrt(np.mean(s ** 2))); B["z"] *= np.sign(B.groupby("pair").z.transform("mean")).replace(0, 1)
m = B.groupby("chrom").z.mean(); a, b = m.align(gs, join="inner"); r = np.corrcoef(a, b)[0, 1]; nu = [np.corrcoef(a, rng.permutation(b.values))[0, 1] for _ in range(10000)]
R(test="(b) oriented mean loss shift per chromosome against GC shift", r=r, p_two_sided=(1 + np.sum(np.abs(nu) >= abs(r))) / 10001, chromosomes=len(a))
H = N2.S; Hc = importlib.import_module("154_mammal_addendum").contrast(Q, "loss", "high"); Hc["z"] = Hc.d / Hc.groupby("pair").d.transform(lambda s: np.sqrt(np.mean(s ** 2))); Hc["z"] *= np.sign(Hc.groupby("pair").z.transform("mean")).replace(0, 1)
m2 = Hc.groupby("chrom").z.mean(); a, b = m2.align(ghi, join="inner"); r2 = np.corrcoef(a, b)[0, 1]; nu = [np.corrcoef(a, rng.permutation(b.values))[0, 1] for _ in range(10000)]
R(test="(b) oriented high-end loss contrast per chromosome against high-end GC excess", r=r2, p_two_sided=(1 + np.sum(np.abs(nu) >= abs(r2))) / 10001, chromosomes=len(a))
def regress_out(D, cov):
    D = D.copy()
    for k, h in D.groupby("pair"):
        x = cov.reindex(h.chrom).values; ok = np.isfinite(x)
        if ok.sum() < 4: continue
        X = np.c_[np.ones(ok.sum()), x[ok]]; D.loc[h.index[ok], "d"] = h.d.values[ok] - X[:, 1] * np.linalg.lstsq(X, h.d.values[ok], rcond=None)[0][1]
    return D
for lab, D, cov in (("(c) W2 loss shift", B[["pair", "chrom", "d"]], gs), ("(d) high-end loss contrast", Hc[["pair", "chrom", "d"]], ghi)):
    base = S.test(D, B=10, seed=1)["coordination"]; aft = S.test(regress_out(D, cov), B=4000, seed=1); nu = np.array([S.test(regress_out(D, pd.Series(rng.permutation(cov.values), index=cov.index)), B=10, seed=1)["coordination"] for _ in range(1000)])
    R(test=lab + ": GC shift regressed out per pair", before=base, after=aft["coordination"], p_after=aft["p"], after_random_covariate_mean=nu.mean(), after_random_covariate_5=np.percentile(nu, 5), rank_of_after_among_random=float((nu < aft["coordination"]).mean()))
pd.DataFrame(out).to_csv("tables/gc_windows.csv", index=False)
