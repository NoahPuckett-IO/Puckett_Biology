"""158_regression_calibration.py -- 157 showed that "regressing a covariate out per pair" (as done in 140 for contiguity and in 157 for GC) raises the coordination statistic even when the covariate is random (W2 0.049 -> mean 0.118 after a randomly permuted GC shift). Cause: the fit has an intercept but only slope*x is subtracted, and x has a non-zero mean, so a common offset is added within every pair. This script redoes the adjustment two defensible ways and calibrates each against covariates permuted across chromosomes (shared covariate: one permutation for all pairs; pair-specific covariates: within pair), 1,000 permutations:
 A  proportional model, d = b x + e (no intercept): residual d - b x. Tests whether the covariate can account for the shared sign.
 B  centred model, d = a + b x + e: residual d - b (x - mean x). Removes only covariation, keeps each pair's mean.
Covariates: chicken GC shift (157, shared) and the two contiguity shifts of 140 (fragmentation, unknown bases; pair-specific). Outcome: W2 loss shift. Writes tables/regression_calibration.csv. 140's row "loss shift, contiguity regressed out per pair" (0.067) used the biased form and is superseded by this table."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); N = N2.N; S = N2.S; rng = np.random.default_rng(158); out = []
R = lambda **k: (out.append(k), print({a: (round(float(b), 4) if isinstance(b, (float, np.floating)) else b) for a, b in k.items()}, flush=True))
rows = []
for a in N.BIRDS:
    for c, s, u, tr, D in pd.read_pickle(f"inputs/nets/{a}.pkl"):
        if tr or not len(D): continue
        f = D[D.level == 1]; g = D[(D.level == 2) & (D.type == "gap")]; rows.append(dict(code=a, chrom=c, u=u, fills=len(f), qN=np.maximum(g.qN, 0).sum()))
W = pd.DataFrame(rows); P = pd.read_csv("tables/nets_pair_windows.csv.gz"); P = P[~P.control]
P = P.merge(W.rename(columns=dict(code="a", fills="fa", qN="qa")), on=["a", "chrom", "u"], how="left").merge(W.rename(columns=dict(code="b", fills="fb", qN="qb")), on=["b", "chrom", "u"], how="left"); P["frag"] = np.log((P.fa + 1) / (P.fb + 1)); P["qn"] = np.log((P.qa + 1e3) / (P.qb + 1e3))
B = N2.shifts(P, "loss").merge(N2.shifts(P.dropna(subset=["frag"]), "frag"), on=["pair", "chrom"], how="left", suffixes=("", "_frag")).merge(N2.shifts(P.dropna(subset=["qn"]), "qn"), on=["pair", "chrom"], how="left", suffixes=("", "_qn"))
V = pd.read_csv("tables/gc_window_values.csv"); V = V[V.half == 0.5e6]; gs = {c: np.polyfit(2 * np.abs(h.u.values - .5) - np.mean(2 * np.abs(h.u.values - .5)), h.gc.values, 1)[0] for c, h in V.groupby("chrom")}; B["d_gc"] = B.chrom.map(gs)
stat = lambda D: S.test(D[["pair", "chrom", "d"]], B=10, seed=1)["coordination"]
def adjust(D, col, model):
    D = D.copy()
    for k, h in D.groupby("pair"):
        x = h[col].values.astype(float); ok = np.isfinite(x)
        if ok.sum() < 4 or np.allclose(x[ok], 0): continue
        y = h.d.values[ok]; xx = x[ok]
        if model == "A": b = (xx @ y) / (xx @ xx); D.loc[h.index[ok], "d"] = y - b * xx
        else: X = np.c_[np.ones(len(xx)), xx]; b = np.linalg.lstsq(X, y, rcond=None)[0][1]; D.loc[h.index[ok], "d"] = y - b * (xx - xx.mean())
    return D
def perm(D, col, shared):
    D = D.copy()
    if shared: m = dict(zip(sorted(gs), rng.permutation([gs[c] for c in sorted(gs)]))); D[col] = D.chrom.map(m)
    else: D[col] = D.groupby("pair")[col].transform(lambda s: rng.permutation(s.values))
    return D
base = stat(B); R(covariate="none", model="-", after=base)
for col, shared in (("d_gc", True), ("d_frag", False), ("d_qn", False)):
    for model in ("A", "B"):
        o = stat(adjust(B, col, model)); nu = np.array([stat(adjust(perm(B, col, shared), col, model)) for _ in range(1000)])
        R(covariate=col[2:], model=model, before=base, after=o, null_mean=nu.mean(), null_5=np.percentile(nu, 5), null_95=np.percentile(nu, 95), share_of_random_below=float((nu < o).mean()))
pd.DataFrame(out).to_csv("tables/regression_calibration.csv", index=False)
