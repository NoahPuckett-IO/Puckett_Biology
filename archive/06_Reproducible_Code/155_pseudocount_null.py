"""155_pseudocount_null.py -- calibrated conditional null for the frozen bird loss statistic (W2), after 153 showed that a pure difference in loss RATE, through the 500-base pseudocount and position-dependent local totals, can by itself produce coordinated slopes (0.099 with no noise).
Null hypothesis: within a species pair, the share of lost bases falling to species X does not depend on position. Under it, shares are exchangeable among windows whose local totals are similar.
Procedure: per pair, windows with total T = lossX + lossY > 0 are put into strata by quintile of T; the observed share f = lossX / T is permuted among windows of the same stratum (across positions and chromosomes); lossX* = f* T; the frozen statistic (132 shifts with pseudocount 500, 50_shift coordination) is recomputed. Keeps the real noise, the real totals and their positional landscape, the pair's overall share; destroys only the share-position link. 1,000 permutations. Also with 3 and 10 strata, and with the pseudocount set to 0 on windows lost in both.
Second part: bird W4 with the tree weight refitted in every permutation (154.m4_refit), as the third audit asked for mammals."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); S = N2.S; A = importlib.import_module("154_mammal_addendum"); rng = np.random.default_rng(155); out = []
R = lambda **k: (out.append(k), print({a: (round(float(b), 5) if isinstance(b, (float, np.floating)) else b) for a, b in k.items()}, flush=True))
D = pd.read_csv("tables/nets_pair_windows.csv.gz"); Q = D[~D.control].reset_index(drop=True); T = (Q.lossX + Q.lossY).values; f = np.where(T > 0, Q.lossX.values / np.where(T > 0, T, 1), np.nan)
stat = lambda d, ps=500: S.test(N2.shifts(d.assign(loss=np.log((d.lossX + ps) / (d.lossY + ps))) if ps else d, "loss"), B=10, seed=1)["coordination"]
obs = stat(Q)
for k in (3, 5, 10):
    grp = []
    for p, h in Q[T > 0].groupby("pair"): q = pd.qcut(T[h.index], k, labels=False, duplicates="drop"); grp += [(i, f"{p}_{s}") for i, s in zip(h.index, q)]
    G = pd.Series(dict(grp)); idx = {g: np.array(v.index) for g, v in G.groupby(G)}; nu = []
    for _ in range(1000 if k == 5 else 300):
        x = Q.lossX.values.astype(float).copy()
        for g, ii in idx.items(): x[ii] = f[rng.permutation(ii)] * T[ii]
        nu.append(stat(Q.assign(lossX=x, lossY=T - x)))
    nu = np.array(nu); R(part="pseudocount null", strata=k, observed=obs, null_mean=nu.mean(), null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= obs)) / (len(nu) + 1), excess=obs - nu.mean())
Z = Q[(Q.lossX > 0) & (Q.lossY > 0)].copy(); Z["loss"] = np.log(Z.lossX / Z.lossY); o0 = S.test(N2.shifts(Z, "loss"), B=10, seed=1)["coordination"]; Tz = (Z.lossX + Z.lossY).values; fz = Z.lossX.values / Tz; nu = []
grp = {}
for p, h in Z.reset_index().groupby("pair"): q = pd.qcut(Tz[h.index], 5, labels=False, duplicates="drop"); [grp.setdefault(f"{p}_{s}", []).append(i) for i, s in zip(h.index, q)]
for _ in range(1000):
    x = Z.lossX.values.astype(float).copy()
    for ii in grp.values(): ii = np.array(ii); x[ii] = fz[rng.permutation(ii)] * Tz[ii]
    nu.append(S.test(N2.shifts(Z.assign(loss=np.log(x / (Tz - x))), "loss"), B=10, seed=1)["coordination"])
nu = np.array(nu); R(part="no pseudocount, windows lost in both", strata=5, observed=o0, null_mean=nu.mean(), null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= o0)) / 1001, excess=o0 - nu.mean())
I = importlib.import_module("124_core"); W = pd.read_csv("tables/nets_species_windows.csv.gz"); W = W[W.code.isin(N2.N.BIRDS)]; W["w"] = W.chrom + "_" + W.u.astype(str); X = W.pivot(index="code", columns="w", values="size"); X = X.loc[X.notna().mean(1) > .6, X.notna().mean() > .6]; Y = X.sub(X.mean(1), axis=0); Y = Y - Y.mean()
ch = np.array([c.split("_")[0] for c in X.columns]); x = np.array([2 * abs(float(c.split("_")[1]) - .5) for c in X.columns]); Tr, nm, _ = N2.birdpairs(); V = Tr.vcv([nm[c] for c in X.index]); V = V / V.max()
idx = lambda m: np.array([np.polyfit(x[np.isfinite(y) & m], y[np.isfinite(y) & m], 1)[0] for y in Y.values])
R(part="bird W4, h refitted per permutation", **A.m4_refit(idx, V, ch, np.unique(ch), I.loo, np.random.default_rng(2027), B=10, R=1000))
pd.DataFrame(out).to_csv("tables/pseudocount_null.csv", index=False)
