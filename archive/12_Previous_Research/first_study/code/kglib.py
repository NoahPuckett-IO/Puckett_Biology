"""kglib.py -- shared functions: trees, independent pairs, PGLS, spread statistics."""
import re
import sys
import numpy as np
import scipy.stats as st
from scipy.optimize import minimize_scalar

sys.setrecursionlimit(20000)


# ------------------------------------------------------------------ trees
def parse_newick(s):
    """Newick -> list of nodes {p: parent, l: branch length, n: name, c: children}; node 0 is the root."""
    s = s.strip().rstrip(";")
    nodes = [{"p": -1, "l": 0.0, "n": "", "c": []}]
    cur = 0
    for t in re.findall(r"\(|\)|,|:[^,()\[\];]+|\[[^\]]*\]|'[^']*'|[^,():\[\];]+", s):
        if t == "(":
            nodes.append({"p": cur, "l": 0.0, "n": "", "c": []})
            nodes[cur]["c"].append(len(nodes) - 1)
            cur = len(nodes) - 1
        elif t == ",":
            pa = nodes[cur]["p"]
            nodes.append({"p": pa, "l": 0.0, "n": "", "c": []})
            nodes[pa]["c"].append(len(nodes) - 1)
            cur = len(nodes) - 1
        elif t == ")":
            cur = nodes[cur]["p"]
        elif t[0] == ":":
            nodes[cur]["l"] = float(t[1:])
        elif t[0] == "[":
            pass
        else:
            nodes[cur]["n"] = t.strip("'")
    return nodes


def tips(nodes):
    return [n["n"] for n in nodes if not n["c"]]


def vcv(nodes, names):
    """Phylogenetic covariance (shared root-to-tip path) among the named tips."""
    idx = {n["n"]: i for i, n in enumerate(nodes) if not n["c"]}
    d = np.zeros(len(nodes))
    for i, n in enumerate(nodes):
        if n["p"] >= 0:
            d[i] = d[n["p"]] + n["l"]
    anc = []
    for t in names:
        a, k = [], idx[t]
        while k != -1:
            a.append(k)
            k = nodes[k]["p"]
        anc.append(a)
    sets = [set(a) for a in anc]
    m = len(names)
    V = np.zeros((m, m))
    for i in range(m):
        for j in range(i, m):
            for k in anc[j]:
                if k in sets[i]:
                    V[i, j] = V[j, i] = d[k]
                    break
    return V


def sister_pairs(nodes, names):
    """Phylogenetically independent species pairs (each species used once, paths do not overlap).
    Closest relatives are joined first. Returns [(a, b, path length), ...]."""
    keep, pairs = set(names), []

    def rec(i):
        n = nodes[i]
        if not n["c"]:
            return (n["n"], n["l"]) if n["n"] in keep else None
        av = [r for r in (rec(j) for j in n["c"]) if r is not None]
        av.sort(key=lambda t: t[1])
        while len(av) >= 2:
            a, b = av.pop(0), av.pop(0)
            pairs.append((a[0], b[0], a[1] + b[1]))
        if av:
            return (av[0][0], av[0][1] + n["l"])
        return None

    rec(0)
    return pairs


def pgls(y, X, V, lam=None):
    """Phylogenetic GLS; Pagel's lambda by maximum likelihood unless given."""
    y, X = np.asarray(y, float), np.asarray(X, float)
    n, D = len(y), np.diag(np.diag(V))

    def fit(l):
        C = l * V + (1 - l) * D
        L = np.linalg.cholesky(C)
        yi, Xi = np.linalg.solve(L, y), np.linalg.solve(L, X)
        b = np.linalg.lstsq(Xi, yi, rcond=None)[0]
        r = yi - Xi @ b
        s2 = r @ r / (n - X.shape[1])
        ll = -0.5 * (n * np.log(r @ r / n) + 2 * np.log(np.diag(L)).sum())
        return b, s2 * np.linalg.inv(Xi.T @ Xi), ll

    if lam is None:
        lam = minimize_scalar(lambda l: -fit(l)[2], bounds=(0, 1), method="bounded").x
    b, cv, ll = fit(lam)
    se = np.sqrt(np.diag(cv))
    return dict(b=b, se=se, p=2 * st.t.sf(np.abs(b / se), n - X.shape[1]), lam=lam, ll=ll, n=n)


# ------------------------------------------------------------------ regression through the origin, bootstrap
def slope0(x, y):
    return float(x @ y / (x @ x))


def boot(fun, n, B=2000, seed=1):
    rng = np.random.default_rng(seed)
    v = np.array([fun(rng.integers(0, n, n)) for _ in range(B)])
    return np.nanpercentile(v, [2.5, 97.5])
