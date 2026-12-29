"""62_compensation_bound.py -- failure to detect is not absence. How much NET compensation inside chromosomes do the observed variance ratios (VR) still allow?
Simulate change on the real regions, species, trees and gaps (as in 12), remove a fraction f of the variance of each chromosome's weighted mean, and find the smallest f for which a VR as high as the observed one is seen in 5% of simulations or fewer. Also the power of the interval rule at each f."""
import sys, importlib, regions as G, pandas as pd, numpy as np, json, warnings; warnings.filterwarnings("ignore"); C6 = importlib.import_module("06_coherence"); S = importlib.import_module("50_shift"); rows = []
obs = {}
for f_ in ("coherence_lep.json", "coherence_birds_fishes_mammals.json", "coherence_birds_new_fishes_new_mammals_new.json"):
    d = json.load(open(f"{G.H}/tables/{f_}")); d = d if isinstance(d, list) else list(d.values()) if "VR" not in d else [d]
    for o in d: obs.setdefault(o.get("group", "lep").split(":")[0], (o["VR"], o["VR_ci"]))
print(obs); NR = int(sys.argv[1]) if len(sys.argv) > 1 else 40
for g in ("fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
    W, p, ch = C6.load(g); T = S.TREES[g.replace("_new", "")](); W = W[(W.notna().mean(axis=1) > .5) & W.index.isin(T.ix)]; V = T.vcv(list(W.index)); V = V / np.diag(V).mean(); Lt = np.linalg.cholesky(V + 1e-6 * np.eye(len(V))); rng = np.random.default_rng(11); q = p[p.species.isin(W.index)]; gs = q.groupby(["species", "chrom"]).mid.max().groupby("species").sum(); ref = W.notna().mean(axis=1).idxmax(); z = q[q.species == ref].set_index("gene"); an = [c.split("|")[0] for c in W.columns]; ok = [i for i, a in enumerate(an) if a in z.index and z.chrom[a] == z.chrom.get(W.columns[i].split("|")[1])]; W = W.iloc[:, ok]; an = [an[i] for i in ok]; chrom = z.chrom[an].to_numpy(dtype=object).astype(str); x = z.mid[an].values / gs[ref]
    K = np.where(chrom[:, None] == chrom[None], np.exp(-np.abs(x[:, None] - x[None]) / .004), 0.) * .6 + .4 * np.eye(len(an)); Lk = np.linalg.cholesky(K + 1e-9 * np.eye(len(K))); M = W.median().values; w = M / M.sum(); same = (chrom[:, None] == chrom[None]).astype(float); P = same * w[None] / (same @ w)[:, None]
    for f in (0., .1, .2, .3, .5, .75):
        for r in range(NR):
            E = Lt @ rng.normal(size=W.shape) @ Lk.T * .3; E = E - (1 - np.sqrt(1 - f)) * E @ P.T; o, _ = C6.analyse(g, W=pd.DataFrame(np.where(W.notna(), M * np.exp(E), np.nan), W.index, W.columns), p=p, ch=ch, B=60); rows.append(dict(group=g, offset=f, VR=o["VR"], hi=o["VR_ci"][1]))
    d = pd.DataFrame(rows); d = d[d.group == g]; t = d.groupby("offset").apply(lambda h: pd.Series(dict(medVR=h.VR.median(), power=(h.hi < 1).mean(), p_ge_obs=(h.VR >= obs[g][0]).mean()))); ex = t.index[t.p_ge_obs <= .05]; print(g, "observed VR %.2f" % obs[g][0], "| smallest net offset excluded:", ex.min() if len(ex) else "none"); print(t.round(2).to_string(), flush=True)
pd.DataFrame(rows).to_csv(G.H + "/tables/compensation_bound.csv", index=False)
