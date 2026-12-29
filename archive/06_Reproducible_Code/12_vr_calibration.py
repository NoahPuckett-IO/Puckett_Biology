"""12_vr_calibration.py -- is the variance ratio centred on 1 when change is only local, and would it detect homeostasis? Data simulated on the real regions, species, trees and missing values."""
import sys, importlib, regions as G, pandas as pd, numpy as np, json, warnings; warnings.filterwarnings("ignore"); C6 = importlib.import_module("06_coherence"); rows = []
TR = dict(fishes=lambda: G.simple_tree("fish_tree.tre"), birds=lambda: G.simple_tree("bird_tree.tre"), mammals=G.mammal_tree)
for g, nrep in (("fishes", 40), ("mammals", 40), ("birds", 40)):
    W, p, ch = C6.load(g); T = TR[g](); W = W[(W.notna().mean(axis=1) > .5) & W.index.isin(T.ix)]; V = T.vcv(list(W.index)); V = V / np.diag(V).mean(); Lt = np.linalg.cholesky(V + 1e-6 * np.eye(len(V))); rng = np.random.default_rng(7)
    q = p[p.species.isin(W.index)]; an = [c.split("|")[0] for c in W.columns]; pv = q.assign(gs=q.groupby(["species", "chrom"]).mid.transform("max")); gs = q.groupby(["species", "chrom"]).mid.max().groupby("species").sum(); ref = W.notna().mean(axis=1).idxmax(); z = q[q.species == ref].set_index("gene"); ok = [i for i, a in enumerate(an) if a in z.index and z.chrom[a] == z.chrom.get(W.columns[i].split("|")[1])]; W = W.iloc[:, ok]; an = [an[i] for i in ok]; chrom = z.chrom[an].to_numpy(dtype=object).astype(str); x = z.mid[an].values / gs[ref]
    K = np.where(chrom[:, None] == chrom[None], np.exp(-np.abs(x[:, None] - x[None]) / .004), 0.) * .6 + .4 * np.eye(len(an)); Lk = np.linalg.cholesky(K + 1e-9 * np.eye(len(K))); M = W.median().values; w = M / M.sum(); same = (chrom[:, None] == chrom[None]).astype(float); P = same * w[None] / (same @ w)[:, None]
    for sc in ("local only", "half of chromosome change offset", "chromosome-wide driver, 5%"):
        for r in range(nrep):
            E = Lt @ rng.normal(size=W.shape) @ Lk.T * .3
            if sc.startswith("half"): E = E - .293 * E @ P.T            # removes half of the variance of each chromosome's weighted mean
            if sc.startswith("chromosome"): u = pd.factorize(chrom)[0]; E = E + .3 * np.sqrt(.05) * (Lt @ rng.normal(size=(len(W), u.max() + 1)))[:, u]
            o, _ = C6.analyse(g, W=pd.DataFrame(np.where(W.notna(), M * np.exp(E), np.nan), W.index, W.columns), p=p, ch=ch, B=200); rows.append(dict(group=g, scenario=sc, VR=o["VR"], lo=o["VR_ci"][0], hi=o["VR_ci"][1], r_far=o["r_far"], rlo=o["r_far_ci"][0], rhi=o["r_far_ci"][1]))
        d = pd.DataFrame([a for a in rows if a["group"] == g and a["scenario"] == sc]); print(g, "|", sc, "| median VR %.2f | interval below 1: %.2f | above 1: %.2f | r_far %.3f | r_far below 0: %.2f above 0: %.2f" % (d.VR.median(), (d.hi < 1).mean(), (d.lo > 1).mean(), d.r_far.median(), (d.rhi < 0).mean(), (d.rlo > 0).mean()), flush=True)
pd.DataFrame(rows).to_csv(G.H + "/tables/vr_calibration.csv", index=False)
