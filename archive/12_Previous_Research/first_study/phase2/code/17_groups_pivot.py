"""17_groups_pivot.py -- (1) are group exponents reproducibly different? (2) divergence-free pivot test of a constant share."""
import os, sys, json, warnings; warnings.filterwarnings("ignore"); H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import numpy as np, pandas as pd, scipy.stats as st, p2lib as L
from scipy.optimize import minimize
O = H + "/../tables/"; S, X = L.species(); rng = np.random.default_rng(11); G = ["Plants", "Lepidoptera", "Fungi", "Vertebrates", "Other animals", "Other insects"]; out = {}
ci = lambda v: [round(float(q), 2) for q in np.nanpercentile(v, [2.5, 97.5])]
def dl(b, se):
    w = 1 / se ** 2; m = (w * b).sum() / w.sum(); Q = (w * (b - m) ** 2).sum(); k = len(b); t2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum())); return m, Q, st.chi2.sf(Q, k - 1), t2, max(0, (Q - k + 1) / Q) if Q else 0
# (1a) meta-analysis over 10 pairings, ln p with family-bootstrap s.e. (p clipped to [.05,6])
meta, est = [], []
for rep in range(10):
    q = L.table(S, X, L.pair_up(S, np.random.default_rng(100 + rep))); q = q[q.s2 < .25]
    for half in ("explore", "confirm"):
        b, se = [], []
        for g in G:
            v = q[(q.group == g) & (q.half == half)]; f = lambda w: np.log(np.clip(L.fit_p(w.U, w.s2, loss="median")["p"], .05, 6)); fam = {k: w for k, w in v.groupby("family")}; ks = list(fam)
            bs = [f(pd.concat([fam[k] for k in rng.choice(ks, len(ks))])) for _ in range(25)]; b.append(f(v)); se.append(max(np.std(bs), .05)); est.append(dict(rep=rep, half=half, group=g, n=len(v), p=np.exp(b[-1]), se_lnp=se[-1]))
        meta.append(dict(rep=rep, half=half, **dict(zip(("lnp", "Q", "pval", "tau2", "I2"), dl(np.array(b), np.array(se))))))
meta, est = pd.DataFrame(meta), pd.DataFrame(est); est.to_csv(O + "group_exponents.csv", index=False); meta.to_csv(O + "group_meta.csv", index=False); print(est.groupby(["half", "group"]).p.describe(percentiles=[.1, .5, .9]).round(2)[["10%", "50%", "90%"]]); print(meta.groupby("half").median(numeric_only=True).round(3))
r = [st.spearmanr(*[est[(est.rep == k) & (est.half == h)].set_index("group").p.reindex(G) for h in ("explore", "confirm")])[0] for k in range(10)]; out["cross_half_rank_corr"] = [float(np.mean(r)), float(min(r)), float(max(r))]; print("group-exponent rank correlation between halves: mean %.2f range %.2f..%.2f" % tuple(out["cross_half_rank_corr"]))
# (1b) held-out families: common exponent, group exponents, partial pooling, theory; group-specific a and b in all
def obj(t, v, lnp, lam, m):
    u, y = np.abs(v.U.values), v.s2.values; sc = np.median(y); u0 = np.median(u); p = np.exp(lnp if lnp is not None else t[2]); mu = np.exp(t[0]) + np.exp(t[1]) * (u / u0) ** p; mu = np.maximum(mu, 1e-12); return np.sum(np.log(mu) + y / sc / mu) + (lam * (t[2] - m) ** 2 if lnp is None else 0)
def fit(v, lnp=None, lam=0, m=0): return min((minimize(obj, [0, -.5] + ([] if lnp is not None else [x]), args=(v, lnp, lam, m), method="Nelder-Mead", options=dict(maxiter=600)) for x in ((0,) if lnp is not None else (-.4, .5))), key=lambda r: r.fun)
def pred(v, te, t, lnp): return np.median(v.s2) * (np.exp(t[0]) + np.exp(t[1]) * (np.abs(te.U.values) / np.median(np.abs(v.U))) ** np.exp(lnp))
dev = lambda y, m: 2 * (y / m - 1 - np.log(y / m)); rows = []
for rep in range(4):
    q = L.table(S, X, L.pair_up(S, np.random.default_rng(300 + rep))); q = q[(q.s2 < .25) & q.group.isin(G)].reset_index(drop=True); fs = pd.unique(q.family); fold = dict(zip(np.random.default_rng(rep).permutation(fs), np.arange(len(fs)) % 8)); k = q.family.map(fold).values; P = {m: np.full(len(q), np.nan) for m in ("constant", "common", "separate", "partial", "theory")}
    for i in range(8):
        tr = {g: q[(k != i) & (q.group == g)] for g in G}; grid = np.log(np.linspace(.2, 2.6, 13)); cm = grid[np.argmin([sum(fit(v, x).fun for v in tr.values()) for x in grid])]
        for g, v in tr.items():
            w = (k == i) & (q.group == g).values; te = q[w]
            if not len(te): continue
            P["constant"][w] = v.s2.mean(); P["common"][w] = pred(v, te, fit(v, cm).x, cm); a = fit(v).x; P["separate"][w] = pred(v, te, a, a[2]); b = fit(v, lam=4, m=cm).x; P["partial"][w] = pred(v, te, b, b[2])
            z, o = L.npmle(v.U, it=400); Va, Vb = L.post_V(v.U, z, o), L.post_V(te.U, z, o); s, sc = Va.mean(), v.s2.mean(); h = lambda t: np.mean(np.log(np.exp(t[0]) + np.exp(t[1]) * Va / s) + v.s2.values / sc / (np.exp(t[0]) + np.exp(t[1]) * Va / s)); t = minimize(h, [-.7, -.7], method="Nelder-Mead").x; P["theory"][w] = sc * (np.exp(t[0]) + np.exp(t[1]) * Vb / s)
    rows.append({m: dev(q.s2.values, p).mean() for m, p in P.items()}); print(rep, {m: round(x, 3) for m, x in rows[-1].items()}, "common p %.2f" % np.exp(cm), flush=True)
pd.DataFrame(rows).to_csv(O + "group_prediction.csv", index=False)
# (2) pivot: given any divergence, R = U^2/s2 ~ k F(1, n-1) if share constant and changes Gaussian. Shape test after scaling to the median.
def pivot(U, s2, n, B=400):
    R = U ** 2 / s2; F = lambda r, kk: st.f.cdf(r / kk, 1, n - 1)
    def stat(r): lk = minimize(lambda t: (np.median(F(r, np.exp(t[0]))) - .5) ** 2, [np.log(np.median(r) / .47)], method="Nelder-Mead").x[0]; return st.kstest(F(r, np.exp(lk)), "uniform").statistic, np.exp(lk)
    d, kk = stat(R); z = [stat(st.f.rvs(1, n - 1, random_state=rng))[0] for _ in range(B)]; return d, kk, (1 + sum(x >= d for x in z)) / (B + 1)
lep, ver, av = pd.read_csv(L.ROOT + "/tables/lepidoptera_pairs.csv"), pd.read_csv(L.ROOT + "/tables/vertebrate_pairs.csv"), None
for nm, v in [("Lepidoptera", lep)] + [("Vertebrates", ver)] + [(g, w) for g, w in ver.groupby("grp") if len(w) >= 25]:
    d, kk, p = pivot(v.U.values, v.s2.values, v.n.values); out["pivot " + nm] = dict(n=len(v), KS=d, k=kk, p=p); print("pivot", nm, len(v), "KS %.3f scale k %.2f p %.3f" % (d, kk, p), flush=True)
R = np.log(lep.U ** 2 / lep.s2); rr = st.spearmanr(R, lep.d); out["pivot_time"] = [float(rr[0]), float(rr[1])]; print("pivot vs branch length (Lep): rho %.2f p %.3f" % tuple(out["pivot_time"])); json.dump(out, open(O + "groups_pivot.json", "w"), indent=1, default=float)
