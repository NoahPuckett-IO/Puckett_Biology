"""12_direct.py -- tests that do not condition on realised |U|: reverse regression, time-resolved, kernel prediction, held-out repeat test."""
import os, sys, warnings; warnings.filterwarnings("ignore"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, scipy.stats as st, p2lib as L
from scipy.optimize import minimize
T = L.ROOT + "/tables/"; OUT = L.ROOT + "/phase2/tables/"; rng = np.random.default_rng(1)
lep, ver = pd.read_csv(T + "lepidoptera_pairs.csv"), pd.read_csv(T + "vertebrate_pairs.csv")
# (1) time-resolved, true homology: ln E[U2] and ln E[s2] against branch length d (gamma quasi-likelihood)
def slope(d, y):
    x = np.log(d) - np.log(d).mean(); f = lambda t: np.mean(t[0] + t[1] * x + y / np.exp(t[0] + t[1] * x)); return minimize(f, [np.log(y.mean()), .5], method="Nelder-Mead").x[1]
d, U2, s2 = lep.d.values, lep.U.values ** 2, lep.s2.values; J = rng.integers(0, len(d), (1000, len(d)))
b = np.array([(slope(d[j], U2[j]), slope(d[j], s2[j])) for j in J]); e = (slope(d, U2), slope(d, s2)); ci = lambda v: np.percentile(v, [2.5, 97.5]).round(2)
print("time exponents Lep: shared %.2f" % e[0], ci(b[:, 0]), "specific %.2f" % e[1], ci(b[:, 1]), "difference %.2f" % (e[0] - e[1]), ci(b[:, 0] - b[:, 1]))
# (2) reverse: E[U2 - s2/n | s2] = c (s2 - tau)^q ; constant share -> q near 1
for nm, q in (("Lep homology", lep), ("Vert homology", ver)):
    y, x = q.U.values ** 2, q.s2.values; f = [slope(x[j], np.maximum(y[j], 1e-9)) for j in rng.integers(0, len(x), (1000, len(x)))]; print("reverse slope of U2 on s2", nm, round(slope(x, y), 2), ci(f))
# (3) kernel prediction: s2(U) = tau + rho E[V|U], E[V|U] from U alone, against free power law; held-out families (10-fold), mean gamma deviance
def dev(y, m): return np.mean(2 * (y / m - 1 - np.log(y / m)))
def cv(q, cl, K=10):
    u = pd.unique(q[cl]); fold = dict(zip(rng.permutation(u), np.arange(len(u)) % K)); k = q[cl].map(fold).values; o = {m: np.zeros(len(q)) for m in ("constant", "kernel", "power")}
    for i in range(K):
        a, b = q[k != i], q[k == i]
        if len(b) == 0: continue
        v, w = L.npmle(a.U, it=600); Va, Vb = L.post_V(a.U, v, w), L.post_V(b.U, v, w); y = a.s2.values; sc = y.mean()
        g = lambda t: np.mean(np.log(np.exp(t[0]) + np.exp(t[1]) * Va / Va.mean()) + y / sc / (np.exp(t[0]) + np.exp(t[1]) * Va / Va.mean())); t = minimize(g, [-.7, -.7], method="Nelder-Mead").x
        o["kernel"][k == i] = sc * (np.exp(t[0]) + np.exp(t[1]) * Vb / Va.mean()); r = L.fit_p(a.U, y); o["power"][k == i] = r["a"] + r["b"] * np.abs(b.U.values) ** r["p"]; o["constant"][k == i] = sc
    return {m: dev(q.s2.values, p) for m, p in o.items()}
S, X = L.species(); R = []
glob = L.table(S, X, L.pair_up(S, np.random.default_rng(7))); glob = glob[glob.s2 < .25]; ver["family"] = ver.fam; lep["family"] = lep.a.str.split("_").str[0]
for nm, q in [("Global congeners", glob), ("Vertebrate homology", ver), ("Lepidoptera homology", lep)] + [(g, v) for g, v in glob.groupby("group") if len(v) > 60]:
    c = cv(q, "family"); R.append(dict(data=nm, n=len(q), **c)); print(nm, len(q), {k: round(v, 3) for k, v in c.items()})
pd.DataFrame(R).to_csv(OUT + "prediction_cv.csv", index=False)
# (4) repeat-density test with predictor and response from disjoint sets of species
W = L.ROOT + "/data/wright2024/"; pm = pd.read_csv(W + "prop.tsv", sep="\t"); pm = pm[pm.assigned_ref_chr != "MZ"]; rp = pd.read_csv(W + "combined_repeat_counts_per_chr_and_Merian.tsv", sep="\t", header=None, names="sp c s e r".split(), low_memory=False).drop_duplicates(["sp", "c"]); rr = dict(zip(zip(rp.sp, rp.c), pd.to_numeric(rp.r, errors="coerce"))); pm["r"] = [rr.get(k) for k in zip(pm.species, pm.chr)]
LM, RM = (pm.pivot_table(index="species", columns="assigned_ref_chr", values=v, aggfunc="first") for v in ("length", "r")); RM = RM.reindex(LM.index); q = RM.div((RM * LM).sum(axis=1) / LM.where(RM.notna()).sum(axis=1), axis=0)
Z = np.array([np.log(LM.loc[b_] / LM.loc[a_]).values for a_, b_ in zip(lep.a, lep.b)]); u = lep.U.values; ks = []
gen = np.array([a.split("_")[0] for a in lep.a]); gen2 = np.array([b.split("_")[0] for b in lep.b]); allg = np.unique(np.r_[gen, gen2])
for i in range(1000):
    tr = set(rng.permutation(allg)[: len(allg) // 2]); P = [g in tr for g in (s.split("_")[0] for s in q.index)]; te = np.array([g not in tr and h not in tr for g, h in zip(gen, gen2)]); te = np.where(te)[0]; te = rng.choice(te, len(te)); qq = q[P].mean().values
    el = np.array([(u[te][~np.isnan(c)] @ c[~np.isnan(c)]) / (u[te][~np.isnan(c)] @ u[te][~np.isnan(c)]) for c in Z[te].T]); ks.append(st.linregress(qq, el).slope)
print("kappa, predictor genera disjoint from response genera: %.2f" % np.median(ks), ci(ks))
# (5) shared fraction at fixed divergence (no conditioning on U): terciles of d
for t, g in lep.groupby(pd.qcut(lep.d, 3)): print("d", t, "C=%.2f" % ((g.U ** 2 - g.s2 / g.n).mean() / ((g.U ** 2 - g.s2 / g.n).mean() + g.s2.mean())))
