"""11_audit.py -- audit of the Phase I exponent: pairings, filter, definitions, influence, groups, constant-share null."""
import os, sys, json, warnings; warnings.filterwarnings("ignore"); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, scipy.stats as st, p2lib as L
from concurrent.futures import ProcessPoolExecutor
OUT = L.ROOT + "/phase2/tables/"; S, X = L.species(); G = ["Lepidoptera", "Plants", "Other animals", "Other insects", "Fungi", "Vertebrates"]
def ps(q, loss="median"): return L.fit_p(q.U, q.s2, loss)["p"]
def one(i):
    rng = np.random.default_rng(1000 + i); out = []; pr = {h: L.pair_up(S[S.half == h], rng) for h in ("explore", "confirm")}
    for h, p in pr.items():
        for how in ("mean", "total", "median", "split", "trim"):
            q = L.table(S, X, p, how); r = L.table(S, X, p); keep = r.set_index("a").s2 < .25; q = q[q.a.map(keep)] if how != "mean" else q
            for f in ((True, False) if how == "mean" else (True,)):
                w = q[q.s2 < .25] if (f and how == "mean") else q
                for l in ("median", "gamma"): out.append((i, h, "All", how, f, l, ps(w, l), len(w)))
                if how == "mean" and f:
                    for g in G: v = w[w.group == g]; out.append((i, h, g, how, f, "median", ps(v), len(v)))
    return out
def null(i):
    """constant specific:shared ratio, Brownian, divergence (x rate) distribution from U alone, real karyotypes, rank matching"""
    rng = np.random.default_rng(5000 + i); q = L.table(S, X, L.pair_up(S, rng)); q = q[q.s2 < .25]; out = []
    for g in ["All"] + G:
        w = q if g == "All" else q[q.group == g]; v, wt = L.npmle(w.U, it=400); V = rng.choice(v, len(w), p=wt); Us = rng.normal(0, np.sqrt(V)); rho, best = .05, None
        tau = 1.2e-3 * .6
        def sim(rho):
            o = []
            for a, VV in zip(w.a, V):
                x = X[a]; e = np.random.default_rng(int(VV * 1e12) % 2**32).normal(0, np.sqrt(rho * VV + tau), len(x)); o.append((np.sort(x + e) - x).var(ddof=1))
            return np.array(o)
        for _ in range(6): s = sim(rho); rho = np.clip(rho * (np.median(w.s2) / np.median(s)) ** 1.2, 1e-5, 5)
        s = sim(rho); out.append((i, g, L.fit_p(Us, s, "median")["p"], ps(w), rho))
    return out
if __name__ == "__main__":
    with ProcessPoolExecutor(2) as ex:
        A = pd.DataFrame([r for o in ex.map(one, range(60)) for r in o], columns="draw half group definition filtered loss p n".split()); A.to_csv(OUT + "audit_exponents.csv", index=False)
        N = pd.DataFrame([r for o in ex.map(null, range(60)) for r in o], columns="draw group p_null p_obs rho".split()); N.to_csv(OUT + "constant_share_null.csv", index=False)
    f = lambda v: f"{v.median():.2f} [{v.quantile(.025):.2f},{v.quantile(.975):.2f}]"
    print(A.groupby(["group", "definition", "filtered", "loss", "half"]).p.apply(f).unstack().to_string()); print(N.groupby("group")[["p_null", "p_obs", "rho"]].agg(f).to_string())
    # influence: leave one genus / family out
    q = L.table(S, X, L.pair_up(S, np.random.default_rng(7))); q = q[q.s2 < .25]; base = ps(q); r = []
    for k in ("genus", "family"):
        for v in q[k].value_counts().index[:60]: r.append((k, v, ps(q[q[k] != v]) - base))
    I = pd.DataFrame(r, columns="level name dp".split()); I.to_csv(OUT + "influence.csv", index=False); print("base", base, I.groupby("level").dp.agg(["min", "max"]))
