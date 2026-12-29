"""19_newleps.py -- frozen test X4: set point in Lepidoptera species absent from Wright et al. 2024, size-ranked chromosomes."""
import os, sys, json, warnings; warnings.filterwarnings("ignore"); H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H + "/../../code"]
import numpy as np, pandas as pd, p2lib as L, kglib as K
from scipy.optimize import minimize
D_ = L.ROOT + "/data/"; s = pd.read_csv(D_ + "species.csv", low_memory=False); tree = K.parse_newick(open(D_ + "wright2024/tree.nwk").read()); tp = set(K.tips(tree)); w = set(pd.read_csv(D_ + "wright2024/prop.tsv", sep="\t").species)
tg = {t.split("_")[0]: t for t in sorted(tp & (w | tp))}; q = s[(s.order == "Lepidoptera") & ~s.species.str.replace(" ", "_").isin(w | tp) & (s.placed >= .9) & (s.contig_n50 >= 1e5) & (s.n_auto == 30) & s.genus.isin(tg)].sort_values("contig_n50", ascending=False).drop_duplicates("genus"); c = pd.read_csv(D_ + "chromosomes.csv.gz").query("kind=='auto'")
Y = np.array([np.sort(np.log(c.length[c.assembly == a].values)) for a in q.assembly]); sp = [tg[g] for g in q.genus]; V = K.vcv(tree, sp); t = np.diag(V); D = t[:, None] + t[None] - 2 * V; print("species", Y.shape)
z13 = open(H + "/13_setpoint.py").read(); exec(z13[z13.index("def ll("):z13.index("res = {}")].replace("dict(maxiter=250", "dict(maxiter=200"))
def rel(Y): R = Y - Y.mean(1, keepdims=True); return R - R.mean(0)
def dA(Y): tr = list(rel(Y).T); return fit("BM", tr)[1] - fit("OU", tr)[1]
rng = np.random.default_rng(2026); prof = (Y - Y.mean(1, keepdims=True)).mean(0); ix = {n["n"]: i for i, n in enumerate(tree) if not n["c"]}
def sim(kind):
    if kind == "BM":
        v = np.zeros((len(tree), 30))
        for i, n in enumerate(tree):
            if n["p"] >= 0: v[i] = v[n["p"]] + np.sqrt(.0197 * rng.lognormal(-.5, 1) * n["l"]) * rng.normal(size=30)
        x = v[[ix[a] for a in sp]] + np.sqrt(.0025) * rng.normal(size=(len(sp), 30))
    else: x = np.linalg.cholesky(.0049 * np.exp(-12.09 * D) + .0006 * np.eye(len(sp))) @ rng.normal(size=(len(sp), 30))
    return np.sort(prof + x, axis=1)
n0 = [dA(sim("BM")) for _ in range(40)]; p1 = [dA(sim("OU")) for _ in range(20)]; thr = max(10, max(n0)); power = float(np.mean(np.array(p1) > thr)); obs = dA(Y)
tr = list(rel(Y).T); f = {k: fit(k, tr) for k in ("BM", "OU", "WN")}; res = dict(n=len(sp), families=int(q.family.nunique()), observed=obs, null_max=max(n0), null=n0, ou=p1, power=power, AIC={k: v[1] for k, v in f.items()}, par={k: np.exp(v[2]).tolist() for k, v in f.items()}); print({k: v for k, v in res.items() if k not in ("null", "ou")}); print("null median %.1f, OU sims median %.1f" % (np.median(n0), np.median(p1)), "PASS" if obs > thr else "FAIL")
i, j = np.triu_indices(len(sp), 1); R = Y - Y.mean(1, keepdims=True); g = pd.DataFrame(dict(d=D[i, j], s2=((Y[i] - Y[j]).var(1, ddof=1)), U2=(Y.mean(1)[i] - Y.mean(1)[j]) ** 2)); print(g.groupby(pd.cut(g.d, [0, .1, .2, .3, .4, .5, 1.5]), observed=True).agg(n=("d", "size"), U2=("U2", "mean"), s2=("s2", "mean")).round(4)); q[["assembly", "species", "family"]].assign(host=sp).to_csv(H + "/../tables/x4_species.csv", index=False); json.dump(res, open(H + "/../tables/x4_newleps.json", "w"), indent=1)
