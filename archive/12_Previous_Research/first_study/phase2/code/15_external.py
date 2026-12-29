"""15_external.py -- frozen external tests X1-X3 (see FROZEN_PLAN_PHASE2.md)."""
import os, sys, re, json, warnings; warnings.filterwarnings("ignore"); H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H + "/../../code"]
import numpy as np, pandas as pd, p2lib as L
from scipy.optimize import minimize
D = H + "/../data/"; O = H + "/../tables/"; out = {}
def newick(s):
    """parent, height-from-root, names"""
    s = re.sub(r"\[[^\]]*\]", "", s); par, ln, nm = [-1], [0.], [""]; cur = 0
    for tok in re.findall(r"[(),;]|[^(),;]+", s[s.index("("):]):
        if tok == "(": par.append(cur); ln.append(0.); nm.append(""); cur = len(par) - 1
        elif tok == ",": par.append(par[cur]); ln.append(0.); nm.append(""); cur = len(par) - 1
        elif tok == ")": cur = par[cur]
        elif tok == ";": break
        else:
            a, _, b = tok.partition(":"); nm[cur] = a.strip().strip("'"); ln[cur] = float(b) if b.strip() else 0.
    par = np.array(par); h = np.zeros(len(par))
    for i in range(1, len(par)): h[i] = h[par[i]] + ln[i]
    return par, h, {n: i for i, n in enumerate(nm) if n}
class Tree:
    def __init__(s, txt): s.p, s.h, s.ix = newick(txt); s.ix = {k: v for k, v in s.ix.items()}
    def mrca_h(s, a, b):
        a, b = s.ix[a], s.ix[b]; A = set()
        while a != -1: A.add(a); a = s.p[a]
        while b not in A: b = s.p[b]
        return s.h[b]
    def time(s, a, b): return (s.h[s.ix[a]] + s.h[s.ix[b]]) / 2 - s.mrca_h(a, b)
bird = Tree(open(D + "BBtreeC2022.tre").read())
txt = open(D + "mamphy.tre").read(); tr = dict(re.findall(r"^\t\t(\d+) ([^,\s]+),?$", txt, re.M)); m = re.search(r"^tree .*$", txt, re.M).group(0); mam = Tree(m[m.index("] ") + 2:] if "[&R]" in m else m); print("mammal translate", len(tr), "tips", len(mam.ix))
mam.ix = {"_".join(tr[k].split("_")[:2]): v for k, v in mam.ix.items() if k in tr}
def slope(d, y, g=None):
    x = np.log(d) - np.log(d).mean(); g = np.zeros(len(d), int) if g is None else g; K = g.max() + 1; m0 = [np.log(y[g == k].mean() if (g == k).any() else y.mean()) for k in range(K)]
    f = lambda t: np.mean(t[g] + t[-1] * x + y / np.exp(np.clip(t[g] + t[-1] * x, -40, 40))); return minimize(f, m0 + [.5], method="Nelder-Mead", options=dict(maxiter=3000)).x[-1]
ci = lambda v: [round(float(q), 3) for q in np.percentile(v, [2.5, 97.5])]
# ---------------- X1
T = ["Beak.Length_Nares", "Beak.Width", "Beak.Depth", "Tarsus.Length", "Wing.Length", "Tail.Length"]
a = pd.read_csv(D + "avonet.csv", encoding="latin1"); n0 = len(a); ti = a["Traits.inferred"].fillna("").astype(str); a = a[~ti.str.contains("Beak|Tarsus|Wing|Tail") & (pd.to_numeric(a["Total.individuals"], errors="coerce") >= 4)]
a["sp"] = a.Species1.str.replace(" ", "_"); a["genus"] = a.sp.str.split("_").str[0]; a = a[a.sp.isin(bird.ix) & (a[T] > 0).all(axis=1)].drop_duplicates("sp").reset_index(drop=True); X = np.log(a[T].values); print("AVONET species used", len(a), "of", n0); out["avonet_species"] = len(a)
rng = np.random.default_rng(2026)
def pairs(within, differ=None):
    P = []; b = a.sample(frac=1, random_state=int(rng.integers(1 << 31)))
    for _, g in b.groupby(within):
        pool = list(g.index)
        while len(pool) > 1:
            i = pool.pop(); j = next((k for k in pool if differ is None or a[differ][k] != a[differ][i]), None)
            if j is None: continue
            pool.remove(j); P.append((i, j))
    q = pd.DataFrame(P, columns=["i", "j"]); z = X[q.j] - X[q.i]; q["U"], q["s2"] = z.mean(1), z.var(1, ddof=1); q["d"] = [bird.time(a.sp[i], a.sp[j]) for i, j in P]; q["family"] = a.Family1.values[q.i]; return q[(q.s2 > 0) & (q.d > 0)].reset_index(drop=True)
A, B, C = pairs("genus"), pairs("Family1", "genus"), pairs("Order1", "Family1"); k = min(len(A), len(B), len(C)); mix = pd.concat([v.sample(k, random_state=1) for v in (A, B, C)], ignore_index=True)
ld = np.log(A.d); lo, hi = np.quantile(ld, [1 / 3, 2 / 3]); E = A[(ld > lo) & (ld < hi)].reset_index(drop=True)
bins = pd.cut(ld, np.linspace(*np.quantile(ld, [.01, .99]), 9), labels=False); mm = max(int(bins.value_counts().min()), 15); F = pd.concat([v.sample(min(mm, len(v)), random_state=1) for _, v in A.groupby(bins)], ignore_index=True)
def dev(y, m): return np.mean(2 * (y / m - 1 - np.log(y / m)))
def cv(q, K=10):
    u = pd.unique(q.family); fold = dict(zip(rng.permutation(u), np.arange(len(u)) % K)); kk = q.family.map(fold).values; o = {m: np.zeros(len(q)) for m in ("constant", "theory", "power")}
    for i in range(K):
        tr_, te = q[kk != i], q[kk == i]
        if not len(te): continue
        v, w = L.npmle(tr_.U, it=600); Va, Vb = L.post_V(tr_.U, v, w), L.post_V(te.U, v, w); y = tr_.s2.values; sc = y.mean(); s = Va.mean(); g = lambda t: np.mean(np.log(np.exp(t[0]) + np.exp(t[1]) * Va / s) + y / sc / (np.exp(t[0]) + np.exp(t[1]) * Va / s)); t = minimize(g, [-.7, -.7], method="Nelder-Mead").x
        o["theory"][kk == i] = sc * (np.exp(t[0]) + np.exp(t[1]) * Vb / s); r = L.fit_p(tr_.U, y); o["power"][kk == i] = r["a"] + r["b"] * np.abs(te.U.values) ** r["p"]; o["constant"][kk == i] = sc
    return {m: round(float(dev(q.s2.values, p)), 4) for m, p in o.items()}
R = []
for nm, q in zip("abcdef", (A, B, C, mix, E, F)):
    v, w = L.npmle(q.U); rho = q.s2.mean() / (q.U ** 2).mean(); P = []
    for _ in range(100): V = rng.choice(v, len(q), p=w / w.sum()); P.append(L.fit_p(rng.normal(size=len(q)) * np.sqrt(V), rho * V * rng.chisquare(5, len(q)) / 5, loss="median")["p"])
    r = dict(design=nm, n=len(q), p_obs=L.fit_p(q.U, q.s2, loss="median")["p"], p_obs_gamma=L.fit_p(q.U, q.s2)["p"], p_pred=np.median(P), lo=np.percentile(P, 2.5), hi=np.percentile(P, 97.5), med_time=q.d.median(), rho=rho); r["inside"] = r["lo"] <= r["p_obs"] <= r["hi"]
    if nm in "ad": r.update(cv(q))
    R.append(r); print(r, flush=True)
R = pd.DataFrame(R); R.to_csv(O + "x1_avonet.csv", index=False); out["X1a_inside"] = int(R.inside.sum()); ad = R[R.design.isin(["a", "d"])]; out["X1b"] = bool((ad.theory <= ad.power + .02).all())
q = pd.concat([A, B, C], ignore_index=True); q.to_csv(O + "x1_pairs.csv", index=False); fam = pd.unique(q.family); G = {f: v.index.values for f, v in q.groupby("family")}; d, U2, s2 = q.d.values, q.U.values ** 2, q.s2.values; bs = []
for _ in range(400): j = np.concatenate([G[f] for f in rng.choice(fam, len(fam))]); bs.append((slope(d[j], U2[j]), slope(d[j], s2[j])))
bs = np.array(bs); e = slope(d, U2), slope(d, s2); out["X1c"] = dict(shared=e[0], shared_ci=ci(bs[:, 0]), specific=e[1], specific_ci=ci(bs[:, 1]), diff=e[0] - e[1], diff_ci=ci(bs[:, 0] - bs[:, 1])); print("X1c", out["X1c"], flush=True)
# ---------------- X3
v = pd.read_csv(L.ROOT + "/tables/vertebrate_pairs.csv"); v = v[v.grp.isin(["mammals", "birds"])]; t = []
for g, x, y in zip(v.grp, v.a.str.replace(" ", "_"), v.b.str.replace(" ", "_")):
    tt = mam if g == "mammals" else bird; t.append(tt.time(x, y) if x in tt.ix and y in tt.ix else np.nan)
v["d"] = t; v = v[(v.d > 0) & (v.s2 > 0)].reset_index(drop=True); print("X3 pairs", v.grp.value_counts().to_dict()); v.to_csv(O + "x3_pairs.csv", index=False); g = (v.grp == "birds").astype(int).values; d, U2, s2 = v.d.values, v.U.values ** 2, v.s2.values; e = slope(d, U2, g), slope(d, s2, g); bs = []
for _ in range(600): j = rng.integers(0, len(v), len(v)); bs.append((slope(d[j], U2[j], g[j]), slope(d[j], s2[j], g[j])))
bs = np.array(bs); out["X3"] = dict(n=len(v), shared=e[0], shared_ci=ci(bs[:, 0]), specific=e[1], specific_ci=ci(bs[:, 1]), diff=e[0] - e[1], diff_ci=ci(bs[:, 0] - bs[:, 1])); print("X3", out["X3"], flush=True)
json.dump(out, open(O + "external_x1_x3.json", "w"), indent=1, default=float)
