"""09_clock.py -- could the Lepidoptera set point be a wrong-clock artefact? Branches of the published tree are substitutions. Size may evolve in time. Refit BM and OU on ultrametric (time-like) versions."""
import regions as G, pandas as pd, numpy as np, json; from scipy.optimize import minimize
W = pd.read_pickle(G.H + "/inputs/lep_regions.pkl"); ch = pd.read_pickle(G.H + "/inputs/lep_chains.pkl")["chains"]; T = G.lep_tree(); sp = [s for s in W.index if W.loc[s].notna().mean() > .6]; W = W.loc[sp]
# prune to sp: keep nodes ancestral to sp
keep = set()
for x in sp:
    i = T.ix[x]
    while i != -1 and i not in keep: keep.add(i); i = T.p[i]
N = sorted(keep); kids = {i: [] for i in N}
for i in N:
    if T.p[i] != -1: kids[T.p[i]].append(i)
bl = {i: T.h[i] - T.h[T.p[i]] if T.p[i] != -1 else 0. for i in N}; tips = {T.ix[x] for x in sp}; root = N[0]
while len(kids[root]) == 1: root = kids[root][0]
# (A) mean path length chronogram, made monotone
cnt, mp = {}, {}
for i in N[::-1]:
    if i in tips: cnt[i], mp[i] = 1, 0.
    else: cnt[i] = sum(cnt[k] for k in kids[i]); mp[i] = sum(cnt[k] * (mp[k] + bl[k]) for k in kids[i]) / cnt[i]
A = {root: mp[root]}
for i in N:
    if i == root or T.p[i] not in A: continue
    A[i] = 0. if i in tips else min(mp[i], A[T.p[i]] * .999)
# (B) autocorrelated log-rate smoothing: ages minimising squared changes of ln rate between parent and child branches
inner = [i for i in N if i in A and i not in tips and i != root]; pos = {i: j for j, i in enumerate(inner)}
def ages(q):
    a = {root: 1.}
    for i in N:
        if i == root or i not in A: continue
        a[i] = 0. if i in tips else a[T.p[i]] / (1 + np.exp(-q[pos[i]]))
    return a
br = [i for i in N if i in A and i != root]; mb = np.median([bl[i] for i in br if bl[i] > 0])
P = np.array([T.p[i] for i in br]); order = {i: j for j, i in enumerate(br)}; par = np.array([order.get(p, -1) for p in P]); lb = np.log(np.array([bl[i] for i in br]) + .02 * mb)
def obj(q): a = ages(q); lr = lb - np.log(np.array([a[T.p[i]] - a[i] for i in br]) + 1e-9); rr = lr[par < 0]; return ((lr[par >= 0] - lr[par[par >= 0]]) ** 2).sum() + ((rr - rr.mean()) ** 2).sum()
q0 = np.array([np.log(max(A[i] / A[T.p[i]], 1e-3) / max(1 - A[i] / A[T.p[i]], 1e-3)) for i in inner]); s = minimize(obj, q0, method="L-BFGS-B", options=dict(maxiter=40, maxfun=10 ** 5)); Bt = ages(s.x); print("smoothing objective %.1f -> %.1f" % (obj(q0), s.fun))
def vcv(a):
    h = {i: a[root] - a[i] for i in a}; an = []
    for x in sp:
        i, l = T.ix[x], []
        while i != -1 and i in a: l.append(i); i = T.p[i]
        an.append(l[::-1])
    n = len(sp); V = np.zeros((n, n))
    for i in range(n):
        V[i, i] = h[an[i][-1]]
        for j in range(i):
            k = root
            for u, v in zip(an[i], an[j]):
                if u != v: break
                k = u
            V[i, j] = V[j, i] = h[k]
    return V
VS = T.vcv(sp); trees = {"substitutions": VS / np.diag(VS).mean(), "time, mean path": vcv(A), "time, smoothed rates": vcv(Bt)}; rng = np.random.default_rng(1); out = []
print("root-to-tip spread in substitutions: cv %.2f, max/min %.1f" % (np.diag(VS).std() / np.diag(VS).mean(), np.diag(VS).max() / np.diag(VS).min()))
np.savez(G.H + "/inputs/lep_time_trees.npz", sp=np.array(sp), **{"V%d" % i: v for i, v in enumerate(trees.values())})
for k in (4, 16, 32):
    B = G.blocks(W, ch, k); B = B.loc[:, B.notna().sum() >= 40]; S, R, c = G.relative(B); Z = R.values; J = rng.choice(Z.shape[1], min(Z.shape[1], 150), replace=False); X = G.pack(Z[:, J])
    for nm, V in trees.items():
        V = V / np.diag(V).mean(); f = {q: G.fit(q, X, V) for q in ("BM", "OU")}; out.append(dict(k=k, tree=nm, AIC_BM=f["BM"]["AIC"], AIC_OU=f["OU"]["AIC"], half_life=np.log(2) / f["OU"]["par"][2], noise_BM=f["BM"]["par"][1], rate_BM=f["BM"]["par"][0], ou_var=f["OU"]["par"][0])); print({a: (round(float(b), 4) if not isinstance(b, str) else b) for a, b in out[-1].items()}, flush=True)
    sz = G.pack((S.values - S.mean())[:, None])
    for nm, V in trees.items(): V = V / np.diag(V).mean(); b, o = G.fit("BM", sz, V), G.fit("OU", sz, V); print("   mean size", nm, "BM %.1f OU %.1f" % (b["AIC"], o["AIC"]), flush=True) if k == 4 else None
pd.DataFrame(out).to_csv(G.H + "/tables/lep_clock.csv", index=False)
