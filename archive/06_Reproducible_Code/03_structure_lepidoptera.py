"""03_structure_lepidoptera.py -- EXPLORATORY: (a) which regions grow with the genome, (b) are deviations shared along a chromosome, (c) does a fused element change size?"""
import regions as G, pandas as pd, numpy as np, json, scipy.stats as st
W = pd.read_pickle(G.H + "/inputs/lep_regions.pkl"); d = pd.read_pickle(G.H + "/inputs/lep_chains.pkl"); ch, mer = d["chains"], d["merian"]; T = G.lep_tree(); sp = [s for s in W.index if W.loc[s].notna().mean() > .6]; W = W.loc[sp]; V = T.vcv(sp); rng = np.random.default_rng(2); out = {}
B = G.blocks(W, ch, 4); B = B.loc[:, B.notna().sum() >= 60]; S, R, c = G.relative(B); cm = {}
for (j, i) in B.columns: ms = pd.Series([mer.get(x) for r in ch[j][i:i + 4] for x in r.split("|")]).dropna(); cm[(j, i)] = ms.mode()[0] if len(ms) else None
M = pd.Series(cm).reindex(B.columns); print("blocks", B.shape, "species size range (ln)", round(S.max() - S.min(), 2))
# (a) elasticity through phylogenetic contrasts under the fitted OU covariance
t = np.diag(V); D = t[:, None] + t[None] - 2 * V; C = .048 * np.exp(-np.log(2) / .13 * D) + .0058 * np.eye(len(V)); Ci = np.linalg.inv(C); s = S.values; el = []
for k in B.columns:
    y = R[k].values; o = np.isfinite(y); P = np.linalg.inv(C[np.ix_(o, o)]); X = np.c_[np.ones(o.sum()), s[o]]; A = np.linalg.inv(X.T @ P @ X); b = A @ X.T @ P @ y[o]; el.append((1 + b[1], np.sqrt(A[1, 1])))
el = pd.DataFrame(el, index=B.columns, columns=["e", "se"]); L = np.log(B.median()); r = st.spearmanr(el.e, L); out["elasticity"] = dict(sd=float(el.e.std()), q05=float(el.e.quantile(.05)), q95=float(el.e.quantile(.95)), rho_length=float(r[0]), slope=float(st.linregress(L, el.e).slope), mean_se=float(el.se.mean())); print("elasticity", out["elasticity"]); pd.concat([el, L.rename("lnL"), M.rename("merian")], axis=1).to_csv(G.H + "/tables/lep_elasticity_blocks.csv")
P0 = None
# (b) correlation of deviations after removing the size-driven part
E = R - pd.DataFrame(np.outer(s - np.mean(s), el.e.values - 1), index=R.index, columns=R.columns); E = E - E.mean(); Z = E / E.std(); col = list(B.columns); Cz = Z.corr(min_periods=50).values; J = np.array([a for a, _ in col]); I = np.array([b for _, b in col]); same = (J[:, None] == J[None]); dist = np.abs(I[:, None] - I[None]) // 4; iu = np.triu(np.ones_like(Cz, bool), 1); mm = M.astype(object).fillna('NA').to_numpy(dtype=str); sameM = (mm[:, None] == mm[None]); rows = []
for lo, hi in ((1, 1), (2, 2), (3, 4), (5, 8), (9, 16), (17, 32), (33, 80)): q = iu & same & (dist >= lo) & (dist <= hi); rows.append(dict(sep=f"{lo}-{hi}", approx_Mb=round(float((lo + hi) / 2 * np.exp(L).median() / 1e6), 2), r=float(np.nanmean(Cz[q])), n=int(q.sum())))
q = iu & ~sameM; rows.append(dict(sep="other chromosome", approx_Mb=None, r=float(np.nanmean(Cz[q])), n=int(q.sum()))); co = pd.DataFrame(rows); print(co.round(3).to_string()); co.to_csv(G.H + "/tables/lep_block_correlation.csv", index=False)
u, sv, vt = np.linalg.svd(Z.fillna(0).values, full_matrices=False); out["pc"] = (sv[:5] ** 2 / (sv ** 2).sum()).tolist(); print("leading axes share of variance", np.round(out["pc"], 3)); ll = [abs(st.spearmanr(vt[i], L)[0]) for i in range(3)]; print("axis vs region length |rho|", np.round(ll, 2))
json.dump(out, open(G.H + "/tables/lep_structure.json", "w"), indent=1)
