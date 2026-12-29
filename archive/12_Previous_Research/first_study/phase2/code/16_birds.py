"""16_birds.py -- frozen external test X2: set points of relative chromosome size in birds, on an external time tree."""
import os, sys, json, warnings; warnings.filterwarnings("ignore"); H = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H, H + "/../../code"]
import numpy as np, pandas as pd, p2lib as L, vert as VT, re
from scipy.optimize import minimize
src = open(H + "/15_external.py").read(); exec(src[src.index("def newick"):src.index("bird = Tree")]); bird = Tree(open(H + "/../data/BBtreeC2022.tre").read())
gg = VT.load_genes(L.ROOT + "/data/genes/birds.genes.tsv.gz"); s = pd.read_csv(L.ROOT + "/data/species.csv", low_memory=False); s = s[s.taxid.isin(gg)].drop_duplicates("taxid").set_index("taxid"); c = pd.read_csv(L.ROOT + "/data/chromosomes.csv.gz"); c = c[c.assembly.isin(s.assembly)]
nrm = lambda x: re.sub(r"^(chr|chromosome|LG)\s*_?", "", str(x), flags=re.I).strip().upper(); LEN = {a: dict(zip(v.name.map(nrm) if False else v["name"].map(nrm), v.length)) for a, v in c[c.kind == "auto"].groupby("assembly")}
ref = gg[9031]; rows = {}
for t in gg:
    if t not in s.index or s.species[t].replace(" ", "_") not in bird.ix: continue
    ho, _ = VT.homologues(ref, gg[t]) if t != 9031 else ([(x, x, 9) for x in ref.acc.unique() if (ref.acc == x).sum() >= 4], 0); name = gg[t].drop_duplicates("acc").set_index("acc").chr; l = LEN.get(s.assembly[t], {}); rows[s.species[t].replace(" ", "_")] = {x: l.get(nrm(name[y])) for x, y, k in ho}
Y = np.log(pd.DataFrame(rows).T.astype(float)); print("species x units before filter", Y.shape); Y = Y.loc[:, Y.notna().mean() >= .6]; Y = Y[Y.notna().mean(axis=1) >= .6]; print("after", Y.shape)
sp = list(Y.index); hh = np.array([bird.h[bird.ix[x]] for x in sp]); V = np.array([[bird.mrca_h(x, y) if x != y else hh[i] for y in sp] for i, x in enumerate(sp)]); V = V / hh.mean(); t = np.diag(V); D = t[:, None] + t[None] - 2 * V
cc = Y.mean() * 0
for _ in range(200): size = Y.sub(cc, axis=1).mean(axis=1); cc = Y.sub(size, axis=0).mean(); cc -= cc.mean()
R = Y.sub(size, axis=0).sub(cc, axis=1); z13 = open(H + "/13_setpoint.py").read(); exec(z13[z13.index("def ll("):z13.index("res = {}")]); res = dict(n_species=len(sp), n_units=R.shape[1], root_age=float(hh.mean()))
for nm, tr in (("mean size", [size.values]), ("relative sizes", [R[c_].values for c_ in R])):
    for kind in ("BM", "OU", "WN"): l, aic, x = fit(kind, tr); res[f"{nm}|{kind}"] = dict(loglik=l, AIC=aic, par=np.exp(x).tolist()); print(nm, kind, "AIC %.1f" % aic, np.round(np.exp(x), 5), "half-life Myr %.1f" % (hh.mean() * np.log(2) / np.exp(x[2])) if kind == "OU" else "", flush=True)
obs = res["relative sizes|BM"]["AIC"] - res["relative sizes|OU"]["AIC"]; par = res["relative sizes|BM"]["par"]; rng = np.random.default_rng(2026); keep = set(); 
for x in sp:
    i = bird.ix[x]
    while i != -1: keep.add(i); i = bird.p[i]
K = sorted(keep); sim = []
for _ in range(40):
    val = {-1: np.zeros(R.shape[1])}; val[0] = np.zeros(R.shape[1])
    for i in K:
        if i: val[i] = val[bird.p[i]] + np.sqrt(par[0] * rng.lognormal(-.5, 1) * max(bird.h[i] - bird.h[bird.p[i]], 0) / hh.mean()) * rng.normal(size=R.shape[1])
    M = np.array([val[bird.ix[x]] for x in sp]) + np.sqrt(par[1]) * rng.normal(size=R.shape); M[~np.isfinite(R.values)] = np.nan; tr = list(M.T); sim.append(fit("BM", tr)[1] - fit("OU", tr)[1])
res["dAIC"] = obs; res["sim_dAIC"] = sim; print("observed dAIC %.1f; simulated max %.1f, median %.1f" % (obs, max(sim), np.median(sim)))
i, j = np.triu_indices(len(sp), 1); A = R.values; q = pd.DataFrame(dict(d=D[i, j] * hh.mean() / 2, U2=(size.values[i] - size.values[j]) ** 2, s2=np.nanvar(A[i] - A[j], axis=1, ddof=1))); q["bin"] = pd.cut(q.d, [0, 10, 20, 40, 60, 80, 120]); g = q.groupby("bin", observed=True).agg(n=("d", "size"), d=("d", "median"), U2=("U2", "mean"), s2=("s2", "mean")); print(g.round(5)); g.to_csv(H + "/../tables/bird_distance_curve.csv"); Y.to_csv(H + "/../tables/bird_unit_log_lengths.csv"); json.dump(res, open(H + "/../tables/x2_birds.json", "w"), indent=1, default=float)
