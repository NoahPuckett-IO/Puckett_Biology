"""p2lib.py -- Phase II library. Independent of the Phase I code (nothing is imported from it)."""
import os, numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.special import logsumexp
ROOT = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../..")
GROUPS = [("Lepidoptera", "Lepidoptera"), ("Hexapoda", "Other insects"), ("Vertebrata", "Vertebrates"), ("Viridiplantae", "Plants"), ("Fungi", "Fungi"), ("Metazoa", "Other animals")]


def species():
    f = ROOT + "/data/species.csv.gz"
    s = pd.read_csv(f, low_memory=False).query("n_auto>=5 and placed>=0.9 and placed<=1.001 and contig_n50>=1e5").drop_duplicates("species")
    s["group"] = s.lineage.map(lambda l: next((g for k, g in GROUPS if k in str(l)), "Protists"))
    c = pd.read_csv(ROOT + "/data/chromosomes.csv.gz").query("kind=='auto'")
    c = c[c.assembly.isin(set(s.assembly))].sort_values(["assembly", "length"])
    return s.set_index("assembly"), {a: np.log(v.to_numpy()) for a, v in c.groupby("assembly").length}


def pair_up(s, rng, rank="genus"):
    t = s[s[rank].notna()]
    if rank == "family":
        t = t[t.genus.notna()].sample(frac=1, random_state=int(rng.integers(1 << 31))).drop_duplicates("genus")
    t = t.assign(r=rng.random(len(t))).sort_values([rank, "n_auto", "r"])
    k = t.groupby([rank, "n_auto"]).cumcount().to_numpy()
    a, g, n = t.index.to_numpy(), t[rank].to_numpy(), t.n_auto.to_numpy()
    i = np.where((k[:-1] % 2 == 0) & (g[:-1] == g[1:]) & (n[:-1] == n[1:]))[0]
    return list(zip(a[i], a[i + 1]))


def measure(x, y, how="mean"):
    """(genome-wide change U, chromosome-specific variance s2) under alternative definitions; x, y sorted log lengths"""
    z = y - x
    if how == "mean": return z.mean(), z.var(ddof=1)
    if how == "total": u = np.log(np.exp(y).sum() / np.exp(x).sum()); return u, ((z - u) ** 2).sum() / (len(z) - 1)
    if how == "median": u = np.median(z); return u, (1.4826 * np.median(np.abs(z - u))) ** 2
    if how == "split": return z[::2].mean(), z[1::2].var(ddof=1)      # disjoint chromosomes: no shared terms
    if how == "trim": w = np.sort(z)[1:-1]; return w.mean(), w.var(ddof=1)


def table(s, X, pairs, how="mean"):
    r = [(a, b, len(X[a]), *measure(X[a], X[b], how)) for a, b in pairs]
    q = pd.DataFrame(r, columns="a b n U s2".split())
    for k in ("group", "genus", "family", "half"): q[k] = s[k].reindex(q.a).to_numpy()
    return q[q.s2 > 0].reset_index(drop=True)


# ---- mean-variance law  E[s2] = a + b|U|^p, gamma quasi-likelihood (mean) or log-scale absolute error (median)
def fit_p(U, s2, loss="gamma", p=None):
    u, y = np.abs(np.asarray(U, float)), np.asarray(s2, float); sc = y.mean() if loss == "gamma" else np.median(y); y = y / sc; u0 = np.median(u[u > 0]); w = u / u0
    def mu(t): return np.exp(t[0]) + np.exp(t[1]) * w ** (p if p is not None else np.exp(t[2]))
    def f(t):
        if np.any(np.abs(t) > 15): return 1e9
        m = mu(t); return np.mean(np.log(m) + y / m) if loss == "gamma" else np.mean(np.abs(np.log(m) - np.log(y)))
    best = min((minimize(f, [np.log(.5), np.log(.5)] + ([] if p is not None else [np.log(q)]), method="Nelder-Mead", options=dict(maxiter=1500, xatol=1e-3, fatol=1e-6)) for q in ((1,) if p is not None else (.6, 1.8))), key=lambda r: r.fun)
    t = best.x; pp = p if p is not None else float(np.exp(t[2]))
    return dict(a=np.exp(t[0]) * sc, b=np.exp(t[1]) * sc / u0 ** pp, p=pp, obj=best.fun)


# ---- theory: U | V ~ N(0, V), V ~ G (divergence time x rate). G by nonparametric ML from U ALONE; then E[V | U]
def npmle(U, K=60, it=1500):
    u2 = np.asarray(U, float) ** 2; v = np.geomspace(max(np.quantile(u2, .02), 1e-7) / 3, u2.max() * 2, K)
    L = -.5 * np.log(v) - .5 * u2[:, None] / v; w = np.full(K, 1 / K)
    for _ in range(it):
        l = L + np.log(w + 1e-300); r = np.exp(l - logsumexp(l, axis=1, keepdims=True)); w = r.mean(0)
    return v, w


def post_V(U, v, w):
    l = -.5 * np.log(v) - .5 * np.asarray(U, float)[:, None] ** 2 / v + np.log(w + 1e-300)
    r = np.exp(l - logsumexp(l, axis=1, keepdims=True)); return r @ v
