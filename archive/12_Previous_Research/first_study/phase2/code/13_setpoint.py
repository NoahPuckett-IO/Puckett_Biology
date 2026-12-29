"""13_setpoint.py -- does relative chromosome size wander freely (Brownian) or return to a set point (OU)? Whole-tree ML, Lepidoptera."""
import os, sys, json, warnings; warnings.filterwarnings("ignore"); H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H + "/../../code"]
import numpy as np, pandas as pd, p2lib as L, kglib as K
from scipy.optimize import minimize
W = L.ROOT + "/data/wright2024/"; pm = pd.read_csv(W + "prop.tsv", sep="\t"); pm = pm[pm.assigned_ref_chr != "MZ"]
Y = np.log(pm.pivot_table(index="species", columns="assigned_ref_chr", values="length", aggfunc="first")); tree = K.parse_newick(open(W + "tree.nwk").read()); tp = set(K.tips(tree))
sp = [s for s in Y.index if Y.loc[s].notna().sum() >= 20 and s in tp]; Y = Y.loc[sp]; V = K.vcv(tree, sp); t = np.diag(V); D = t[:, None] + t[None] - 2 * V
cc = Y.mean() * 0
for _ in range(200): size = Y.sub(cc, axis=1).mean(axis=1); cc = Y.sub(size, axis=0).mean(); cc -= cc.mean()
R = Y.sub(size, axis=0).sub(cc, axis=1)
def ll(th, kind, traits):
    s, tau = np.exp(th[0]), np.exp(th[1]); a = np.exp(th[2]) if kind == "OU" else 0; out = 0
    if kind == "WN": C = (s + tau) * np.eye(len(D))
    else: C = (s * V if kind == "BM" else s * np.exp(-a * D)) + tau * np.eye(len(D))
    cache = {}
    for y in traits:
        ok = np.isfinite(y); k = ok.tobytes()
        if k not in cache: c = np.linalg.cholesky(C[np.ix_(ok, ok)]); o = np.linalg.solve(c, np.ones(ok.sum())); cache[k] = (c, o, 2 * np.log(np.diag(c)).sum())
        c, o, ld = cache[k]; z = np.linalg.solve(c, y[ok]); m = o @ z / (o @ o); r = z - m * o; out += -.5 * (ld + r @ r + ok.sum() * np.log(2 * np.pi))
    return out
def fit(kind, tr):
    best = None
    for a0 in ((0,) if kind != "OU" else (0., 2.)):
        x0 = [np.log(np.nanvar(np.concatenate(tr)) * (2 if kind == "BM" else 1)), -7.] + ([a0] if kind == "OU" else []); r = minimize(lambda q: -ll(q, kind, tr) if np.all(np.abs(q) < 14) else 1e9, x0, method="Nelder-Mead", options=dict(maxiter=250, xatol=.01, fatol=.05)); best = r if best is None or r.fun < best.fun else best
    k = len(best.x) + len(tr); return -best.fun, 2 * best.fun + 2 * k, best.x
res = {}
for nm, tr in (("total size", [size.values]), ("relative sizes", [R[c].values for c in R])):
    for kind in ("BM", "OU", "WN"):
        l, aic, x = fit(kind, tr); res[f"{nm}|{kind}"] = dict(loglik=l, AIC=aic, par=np.exp(x).tolist()); print(nm, kind, "lnL %.1f AIC %.1f" % (l, aic), "par", np.round(np.exp(x), 4), "half-life %.3f" % (np.log(2) / np.exp(x[2])) if kind == "OU" else "", flush=True)
b = [(c, fit("BM", [R[c].values])[1] - fit("OU", [R[c].values])[1]) for c in R]; b = pd.DataFrame(b, columns=["merian", "dAIC_BM_minus_OU"]); b.to_csv(L.ROOT + "/phase2/tables/setpoint_by_chromosome.csv", index=False); print("chromosomes favouring OU by >2:", (b.dAIC_BM_minus_OU > 2).sum(), "of", len(b))
# observed plateau: all species pairs binned by distance
i, j = np.triu_indices(len(sp), 1); A = R.values; s2 = np.nanvar(A[i] - A[j], axis=1, ddof=1); U2 = (size.values[i] - size.values[j]) ** 2; d = D[i, j]; q = pd.DataFrame(dict(d=d, U2=U2, s2=s2)); q["bin"] = pd.cut(q.d, [0, .05, .1, .2, .4, .6, .8, 1, 1.3, 3]); g = q.groupby("bin", observed=True).agg(n=("d", "size"), d=("d", "median"), U2=("U2", "mean"), s2=("s2", "mean"), s2med=("s2", "median")); print(g.round(4)); g.to_csv(L.ROOT + "/phase2/tables/distance_curve.csv")
# parametric check: data simulated under the fitted BM+noise; how often would OU win by as much?
x = res["relative sizes|BM"]["par"]; obs = res["relative sizes|BM"]["AIC"] - res["relative sizes|OU"]["AIC"]; rng = np.random.default_rng(0); c = np.linalg.cholesky(x[0] * V + x[1] * np.eye(len(V))); sim = []
for _ in range(20):
    S = c @ rng.normal(size=(len(V), R.shape[1])); S[~np.isfinite(R.values)] = np.nan; tr = [v for v in S.T]; sim.append(fit("BM", tr)[1] - fit("OU", tr)[1])
print("observed dAIC", round(obs, 1), "max under simulated BM", round(max(sim), 1)); res["sim_max_dAIC"] = max(sim); json.dump(res, open(L.ROOT + "/phase2/tables/setpoint.json", "w"), indent=1)
