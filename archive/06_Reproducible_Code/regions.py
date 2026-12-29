"""regions.py -- library: conserved gene-to-gene regions, trees, and Gaussian tree models with missing data.

A *region* is the stretch between two anchor genes that are neighbours (no other anchor between) in most species.
Runs of consecutive regions give blocks at any scale. Relative size = log length minus species effect minus region effect.
"""
import os, re, sys, numpy as np, pandas as pd
from scipy.optimize import minimize
H = os.path.dirname(os.path.abspath(__file__)); R0 = os.environ.get("PHASE1", "/home/claude/results")

class Tree:
    def __init__(s, txt, rename=None):
        txt = re.sub(r"\[[^\]]*\]", "", txt); p, l, nm = [-1], [0.], [""]; cur = 0
        for t in re.findall(r"[(),;]|[^(),;]+", txt[txt.index("("):]):
            if t == "(": p.append(cur); l.append(0.); nm.append(""); cur = len(p) - 1
            elif t == ",": p.append(p[cur]); l.append(0.); nm.append(""); cur = len(p) - 1
            elif t == ")": cur = p[cur]
            elif t == ";": break
            else: a, _, b = t.partition(":"); nm[cur] = a.strip().strip("'"); l[cur] = float(b) if b.strip() else 0.
        s.p = np.array(p); s.h = np.zeros(len(p))
        for i in range(1, len(p)): s.h[i] = s.h[p[i]] + l[i]
        kids = set(p); s.ix = {(rename(n) if rename else n): i for i, n in enumerate(nm) if n and i not in kids}
    def vcv(s, sp):
        """shared path length from the most recent common ancestor of the set"""
        anc = []
        for x in sp:
            i, a = s.ix[x], []
            while i != -1: a.append(i); i = s.p[i]
            anc.append(a[::-1])
        n = len(sp); V = np.zeros((n, n))
        for i in range(n):
            V[i, i] = s.h[anc[i][-1]]
            for j in range(i):
                k = 0
                for u, v in zip(anc[i], anc[j]):
                    if u != v: break
                    k = u
                V[i, j] = V[j, i] = s.h[k]
        return V - V.min() if n > 1 else V

def lep_tree(): return Tree(open(R0 + "/data/wright2024/tree.nwk").read())
def mammal_tree():
    txt = open(H + "/inputs/mammal_tree.tre").read(); tr = dict(re.findall(r"^\t\t(\d+) ([^,\s]+),?$", txt, re.M)); m = re.search(r"^tree .*$", txt, re.M).group(0)
    return Tree(m[m.index("("):] if "[&R]" not in m else m[m.index("[&R]") + 4:], rename=lambda k: "_".join(tr.get(k, k).split("_")[:2]))
def simple_tree(f): return Tree(open(H + "/inputs/" + f).read())

def adjacency(pos, min_species=.5, min_genes=3):
    """pos: DataFrame species, gene, chrom, mid (single-copy). Returns long table species, region (a|b), length; only regions adjacent in >= min_species of species that carry both anchors on any chromosome."""
    pos = pos.sort_values(["species", "chrom", "mid"]).reset_index(drop=True); g = pos.groupby(["species", "chrom"], sort=False); a = pos.assign(b=g.gene.shift(-1), m2=g.mid.shift(-1)).dropna(subset=["b"]); lo = np.where(a.gene < a.b, a.gene, a.b); hi = np.where(a.gene < a.b, a.b, a.gene)
    r = pd.DataFrame(dict(species=a.species.values, a=lo, b=hi, length=(a.m2 - a["mid"]).values)); n = r.groupby(["a", "b"]).size().rename("n").reset_index()
    P = pd.crosstab(pos.gene, pos.species).clip(upper=1); ix = {k: i for i, k in enumerate(P.index)}; M = P.values.astype(np.int32); n = n[n.n >= min_species * .5 * M.shape[1]]
    both = np.array([(M[ix[x]] & M[ix[y]]).sum() for x, y in zip(n.a, n.b)]); n = n[n.n >= min_species * both]; r = r.merge(n[["a", "b"]], on=["a", "b"]); r["region"] = r.a + "|" + r.b; return r[r.length > 0]

def chains(regions):
    """order conserved regions into runs: each gene has at most two conserved neighbours (majority rule makes this nearly automatic)"""
    nb = {}
    for k in regions:
        a, b = k.split("|"); nb.setdefault(a, []).append(b); nb.setdefault(b, []).append(a)
    bad = {g for g, v in nb.items() if len(v) > 2}; nb = {g: [x for x in v if x not in bad] for g, v in nb.items() if g not in bad}; seen, out = set(), []
    for s in sorted(nb):
        if s in seen or len(nb[s]) != 1: continue
        run, cur, prev = [s], s, None; seen.add(s)
        while True:
            nx = [x for x in nb[cur] if x != prev and x not in seen]
            if not nx: break
            prev, cur = cur, nx[0]; seen.add(cur); run.append(cur)
        if len(run) > 1: out.append(["|".join(sorted((x, y))) for x, y in zip(run, run[1:])])
    return out

def blocks(W, ch, k):
    """sum k consecutive regions; a species has a value only when every region in the block is intact"""
    c = {}
    for j, r in enumerate(ch):
        r = [x for x in r if x in W.columns]
        for i in range(0, len(r) - k + 1, k): c[(j, i)] = W[r[i:i + k]].sum(axis=1, min_count=k) if k > 1 else W[r[i]]
    return pd.DataFrame(c)

def relative(L, it=60):
    """log lengths -> (species size, relative sizes) by alternating means with missing data"""
    Y = np.log(L); c = Y.mean() * 0
    for _ in range(it): s = Y.sub(c, axis=1).mean(axis=1); c = Y.sub(s, axis=0).mean(); c -= c.mean()
    return s, Y.sub(s, axis=0).sub(c, axis=1), c

def cov(kind, th, V, D):
    s, tau = np.exp(th[0]), np.exp(th[1]); I = np.eye(len(V))
    if kind == "WN": return (s + tau) * I
    if kind == "BM": return s * V + tau * I
    if kind == "OU": return s * np.exp(-np.exp(th[2]) * D) + tau * I
    if kind == "LB": r = np.exp(th[2]); m = V.max(); return s * (np.exp(r * (V - m)) - np.exp(-r * m)) / r + tau * I          # accelerating Brownian motion
def loglik(kind, th, X, V, D):
    """restricted likelihood (each region's own mean integrated out); missing species removed by block inversion, so one factorisation serves all regions"""
    Y, miss, nobs = X; C = cov(kind, th, V, D); c = np.linalg.cholesky(C); ld = 2 * np.log(np.diag(c)).sum(); Ci = np.linalg.inv(c); P = Ci.T @ Ci; PY = P @ Y; O = np.where(miss, 0., 1.); PO = P @ O
    yy, oo, oy = (Y * PY).sum(0), (O * PO).sum(0), (O * PY).sum(0); tot = 0.
    for j in range(Y.shape[1]):
        m = np.flatnonzero(miss[:, j]); L = ld; a, b, d = yy[j], oo[j], oy[j]
        if len(m):
            q = np.linalg.cholesky(P[np.ix_(m, m)]); z = np.linalg.solve(q, np.c_[PY[m, j], PO[m, j]]); a -= z[:, 0] @ z[:, 0]; b -= z[:, 1] @ z[:, 1]; d -= z[:, 0] @ z[:, 1]; L += 2 * np.log(np.diag(q)).sum()
        tot += -.5 * (a - d * d / b + L + np.log(b) + (nobs[j] - 1) * np.log(2 * np.pi))
    return tot
def pack(A, min_n=20):
    ok = np.isfinite(A); k = ok.sum(0) >= min_n; A, ok = A[:, k], ok[:, k]; return np.where(ok, A, 0.), ~ok, ok.sum(0)
def fit(kind, X, V, starts=None):
    t = np.diag(V); D = t[:, None] + t[None] - 2 * V; dm = np.median(D[D > 0]); v0 = float(np.mean((X[0] ** 2).sum(0) / X[2])); st = starts or {"WN": [[np.log(v0), -12]], "BM": [[np.log(v0 / t.mean()), np.log(v0 / 5)], [np.log(v0 / t.mean() / 3), np.log(v0 / 2)]], "OU": [[np.log(v0), np.log(v0 / 5), np.log(a / dm)] for a in (.7, 5)], "LB": [[np.log(2 * v0 / t.mean()), np.log(v0 / 5), np.log(a / t.mean())] for a in (1., 5.)]}[kind]
    def f(q):
        if np.any(np.abs(q) > 25): return 1e12
        try: return -loglik(kind, q, X, V, D)
        except np.linalg.LinAlgError: return 1e12
    b = min((minimize(f, s, method="Nelder-Mead", options=dict(maxiter=220, xatol=.01, fatol=.05)) for s in st), key=lambda r: r.fun); return dict(kind=kind, lnL=-b.fun, AIC=2 * b.fun + 2 * len(b.x), par=np.exp(b.x).tolist())
