"""07_reversion.py GROUP -- frozen tests V1 and V4: power first, then the real data."""
import sys, json, regions as G, pandas as pd, numpy as np
g = sys.argv[1]; base = g.replace("_new", ""); W = pd.read_pickle(f"{G.H}/inputs/{g}_regions.pkl"); ch = pd.read_pickle(f"{G.H}/inputs/{g}_chains.pkl")["chains"]; T = dict(fishes=lambda: G.simple_tree("fish_tree.tre"), birds=lambda: G.simple_tree("bird_tree.tre"), mammals=G.mammal_tree, lep=G.lep_tree)[base](); W = W[(W.notna().mean(axis=1) > .5) & W.index.isin(T.ix)]; sp = list(W.index); V0 = T.vcv(sp); dep = np.diag(V0).mean(); V = V0 / dep; t = np.diag(V); D = t[:, None] + t[None] - 2 * V; rng = np.random.default_rng(2026); out = dict(group=g, species=len(sp), depth_Myr=float(dep))
anc = set()
for x in sp:
    i = T.ix[x]
    while i != -1: anc.add(i); i = T.p[i]
anc = sorted(anc); ro = [i for i in anc]
def prep(k, nmax=150): B = G.blocks(W, ch, k) if k > 1 else W; B = B.loc[:, B.notna().sum() >= max(20, .5 * len(sp))]; S, R, c = G.relative(B); A = R.values; J = rng.choice(A.shape[1], min(nmax, A.shape[1]), replace=False); return A[:, J], A.shape[1]
def dA(A):
    X = G.pack(A, 15); b, o = G.fit("BM", X, V), G.fit("OU", X, V)
    if o["AIC"] > b["AIC"] + 2.5:                       # OU contains BM as a limit, so a worse fit means the optimiser stuck: restart near the BM solution
        o = G.fit("OU", X, V, starts=[[np.log(b["par"][0] / 2 / a), np.log(b["par"][1]), np.log(a)] for a in (.02, .2, 1.)]); o = o if o["AIC"] < b["AIC"] + 2 else dict(o, AIC=b["AIC"] + 2)
    return b["AIC"] - o["AIC"], b, o
def simBM(par, A):
    n = A.shape[1]; v = {-1: np.zeros(n)}
    for i in anc: l = max(T.h[i] - T.h[T.p[i]], 0) / dep if T.p[i] != -1 else 0.; v[i] = v[T.p[i]] + np.sqrt(par[0] * rng.lognormal(-.5, 1) * l) * rng.normal(size=n)
    Y = np.array([v[T.ix[x]] for x in sp]) + np.sqrt(par[1]) * rng.normal(size=A.shape); Y[~np.isfinite(A)] = np.nan; return Y - np.nanmean(Y, 1, keepdims=True)
A, n1 = prep(1); print(g, "species", len(sp), "regions", n1, "used", A.shape[1], flush=True)
L = np.linalg.cholesky(.139 * np.exp(-np.log(2) / .5 * D) + .041 * np.eye(len(sp))); pw = []
for _ in range(6): Y = L @ rng.normal(size=A.shape); Y[~np.isfinite(A)] = np.nan; pw.append(dA(Y)[0])
Lb = [dA(simBM((.139, .041), A))[0] for _ in range(6)]; L2 = np.linalg.cholesky(.2 * np.exp(-np.log(2) / 1.5 * D) + .041 * np.eye(len(sp))); p2 = []
for _ in range(6): Y = L2 @ rng.normal(size=A.shape); Y[~np.isfinite(A)] = np.nan; p2.append(dA(Y)[0])
out["power_sim_OU"] = pw; out["power_sim_OU_1.5depth"] = p2; out["power_sim_BM"] = Lb; print("power check, OU sims half-life 0.5 depth", np.round(pw), "1.5 depth", np.round(p2), "BM sims", np.round(Lb), flush=True)
o, b, u = dA(A); null = [dA(simBM(b["par"], A))[0] for _ in range(20)]; hl = np.log(2) / u["par"][2]; out.update(dAIC=o, null=null, V1=bool(o > max(10, max(null))), half_life_depths=hl, half_life_Myr=hl * dep, ou=u["par"], bm=b["par"]); print("V1 dAIC %.0f null max %.0f %s half-life %.2f depths = %.0f Myr" % (o, max(null), out["V1"], hl, hl * dep), "OU var %.4f noise %.4f" % tuple(u["par"][:2]), flush=True); out["scales"] = [dict(k=1, n=n1, half_life_Myr=hl * dep, var=u["par"][0], noise=u["par"][1])]
for k in (2, 4) if base != "lep" else (4, 16):
    A, n = prep(k)
    if A.shape[1] < 15: continue
    o, b, u = dA(A); h = np.log(2) / u["par"][2] * dep; out["scales"].append(dict(k=k, n=n, dAIC=o, half_life_Myr=h, var=u["par"][0], noise=u["par"][1])); print("k", k, "n", n, "dAIC %.0f half-life %.0f Myr var %.4f noise %.4f" % (o, h, *u["par"][:2]), flush=True)
json.dump(out, open(f"{G.H}/tables/reversion_{g}.json", "w"), indent=1)
