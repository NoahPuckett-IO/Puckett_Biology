"""02_scale_lepidoptera.py -- EXPLORATORY: at what scale does relative size stop drifting? BM, accelerating BM, OU and white noise for blocks of 1..128 regions."""
import regions as G, pandas as pd, numpy as np, json
W = pd.read_pickle(G.H + "/inputs/lep_regions.pkl"); ch = pd.read_pickle(G.H + "/inputs/lep_chains.pkl")["chains"]; T = G.lep_tree(); rng = np.random.default_rng(1); out = []; sp = [s for s in W.index if W.loc[s].notna().mean() > .6]; W = W.loc[sp]; V = T.vcv(sp); t = np.diag(V); D = t[:, None] + t[None] - 2 * V; print("species", len(sp), "tree depth %.2f" % t.mean())
for k in (1, 2, 4, 8, 16, 32, 64):
    B = G.blocks(W, ch, k); B = B.loc[:, B.notna().sum() >= 40]
    if B.shape[1] < 8: continue
    s, R, c = G.relative(B); A = R.values; nt = A.shape[1]; J = rng.choice(nt, min(nt, 250), replace=False); X = G.pack(A[:, J]); f = {q: G.fit(q, X, V) for q in ("BM", "LB", "OU", "WN")}; L = np.nanmedian(B.values); ou = f["OU"]["par"]
    d = dict(k=k, n=nt, used=len(J), median_kb=L / 1e3, var=np.nanmedian(np.nanvar(A, 0)), half_life=np.log(2) / ou[2], ou_var=ou[0], noise=ou[1], **{"dAIC_" + q: f[q]["AIC"] - f["OU"]["AIC"] for q in ("BM", "LB", "WN")}); out.append(d); print({a: round(float(b), 4) for a, b in d.items()}, flush=True)
pd.DataFrame(out).to_csv(G.H + "/tables/lep_scale.csv", index=False)
