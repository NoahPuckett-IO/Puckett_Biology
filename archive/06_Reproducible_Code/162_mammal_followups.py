"""162_mammal_followups.py -- EXPLORATORY follow-ups to the mammal alignment test, written after it was opened (22 December 2026). They cannot change the frozen verdict.
1 promised by the frozen plan: loss, net and gain agreement without pairs that contain a great ape; contiguity (fragmentation, unknown bases) as in 140, without its biased per-pair regression.
2 leave one pair out; share of the signed sum supplied by the top pairs; share of chromosome pairs with the same sign.
3 net length: position-destroying null (net values permuted within pair over all windows, 1,000), which keeps every pair's amount of change and noise.
4 M5 without phylogenetic double counting: difference between the two species of a pair in the alignment index against the same difference in the gene-based index (sign flips).
5 why the frozen M4 (20 random chromosome splits) and its sensitivity version (10 splits) report different r: distribution of r over 400 single splits.
Writes tables/mammal_followups.csv and tables/mammal_pair_contributions.csv."""
import importlib, os, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); S = N2.S; rng = np.random.default_rng(162); out = []
R = lambda **k: (out.append(k), print({a: (round(float(b), 4) if isinstance(b, (float, np.floating)) else b) for a, b in k.items()}, flush=True))
P = pd.read_csv("tables/mammal_pair_windows.csv.gz"); rows = []
for a in sorted(set(P.a) | set(P.b)):
    for suf in ("", "_b"):
        for c, s, u, tr, D in pd.read_pickle(f"inputs/nets_mammals/{a}{suf}.pkl"):
            if tr or not len(D): continue
            g = D[(D.level == 2) & (D.type == "gap")]; rows.append(dict(code=a, chrom=c, u=u, fills=int((D.level == 1).sum()), qN=np.maximum(g.qN, 0).sum()))
W = pd.DataFrame(rows); P = P.merge(W.rename(columns=dict(code="a", fills="fa", qN="qa")), on=["a", "chrom", "u"], how="left").merge(W.rename(columns=dict(code="b", fills="fb", qN="qb")), on=["b", "chrom", "u"], how="left")
P["frag"] = np.log((P.fa + 1) / (P.fb + 1)); P["qn"] = np.log((P.qa + 1e3) / (P.qb + 1e3)); Q = P[~P.control]; K = P[P.control]
part = lambda x: ((x.sum() / np.sqrt(np.mean(x ** 2))) ** 2 - len(x)) / (len(x) - 1); tab = {}
for y in ("loss", "net", "gain"):
    B = N2.shifts(Q, y); r = S.test(B, B=10000, seed=1); R(test=f"{y}: all pairs", **r)
    ape = Q[Q.a.str.match("PanPan|PanTro|GorGor|PonAbe") | Q.b.str.match("PanPan|PanTro|GorGor|PonAbe")].pair.unique(); R(test=f"{y}: without great-ape pairs", **S.test(B[~B.pair.isin(ape)], B=10000, seed=1))
    v = pd.Series({k: part(h.d.values) for k, h in B.groupby("pair")}); n = B.groupby("pair").size(); tab[y] = v; t = v.sort_values(ascending=False)
    loo = [(v.drop(k)).sum() / n.drop(k).sum() for k in v.index]; pl = [S.test(B[B.pair != k], B=4000, seed=1)["p"] for k in v.index]; same = [(lambda k, m: 1 - 2 * k * (m - k) / (m * (m - 1)))((h.d > 0).sum(), len(h)) for _, h in B.groupby("pair")]
    R(test=f"{y}: pair by pair", positive_pairs=int((v > 0).sum()), pairs=len(v), top_pair_share=t.iloc[0] / v.sum(), top3_share=t.iloc[:3].sum() / v.sum(), loo_min=min(loo), loo_max=max(loo), loo_p_max=max(pl), same_direction=float(np.mean(same)))
T = pd.DataFrame(tab); nm = Q.drop_duplicates("pair").set_index("pair")[["a", "b"]]; T = nm.join(T); T.to_csv("tables/mammal_pair_contributions.csv"); print(T.round(2).to_string())
for lab, D in (("test pairs", Q), ("controls", K)):
    for col in ("frag", "qn"):
        b = N2.shifts(D.dropna(subset=[col]), col); R(test=f"{lab}: {col} shift shared across chromosomes", **(S.test(b, B=10000, seed=1) if len(b) and (b.d != 0).any() else {}))
m = lambda c: N2.shifts(Q, c).groupby("pair").d.mean()
for y in ("loss", "net", "gain"):
    for x in ("frag", "qn"):
        a, b = m(y).align(m(x), join="inner"); r = np.corrcoef(a, b)[0, 1]; nu = [np.corrcoef(a, b * rng.choice([-1, 1], len(b)))[0, 1] for _ in range(4000)]; R(test=f"pair mean {y} shift against {x} shift", r=r, p=(1 + np.sum(np.abs(nu) >= abs(r))) / 4001, pairs=len(a))
o = S.test(N2.shifts(Q, "net"), B=10, seed=1)["coordination"]; nu = np.array([S.test(N2.shifts(Q.assign(net=Q.groupby("pair").net.transform(lambda s: rng.permutation(s.values))), "net"), B=10, seed=1)["coordination"] for _ in range(1000)])
R(test="net: position-destroying null", observed=o, null_mean=nu.mean(), null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= o)) / 1001)
Dw = pd.read_csv("tables/mammal_species_windows.csv.gz"); A = pd.read_csv("tables/mammal_assemblies.csv").set_index("code").species; Dw = Dw[Dw.code.isin(set(Q.a) | set(Q.b))]; Dw["w"] = Dw.chrom + "_" + Dw.u.astype(str); X = Dw.pivot(index="code", columns="w", values="size"); X = X.loc[:, X.notna().mean() > .6]; Y = X.sub(X.mean(1), axis=0); Y = Y - Y.mean(); x = np.array([2 * abs(float(c.split("_")[1]) - .5) for c in X.columns]); ix = pd.Series({c: np.polyfit(x[np.isfinite(y)], y[np.isfinite(y)], 1)[0] for c, y in zip(Y.index, Y.values)})
E = pd.read_csv("tables/trait_species.csv"); E = E[E.group.isin(["mammals", "mammals_new"])].groupby("species").E.mean(); d = np.array([(ix[a] - ix[b], E[A[a]] - E[A[b]]) for a, b in nm.values if A[a] in E.index and A[b] in E.index]); c0 = lambda p, q: (p @ q) / np.sqrt((p @ p) * (q @ q)); o = c0(d[:, 0], d[:, 1]); nu = [c0(d[:, 0] * rng.choice([-1, 1], len(d)), d[:, 1]) for _ in range(10000)]
R(test="M5 on differences within pairs", r=o, pairs=len(d), p=(1 + np.sum(np.array(nu) >= o)) / 10001)
I = importlib.import_module("124_core"); Yv = Y.values; ch = np.array([c.split("_")[0] for c in X.columns]); uc = np.unique(ch); V = S.TREES["mammals"]().vcv([A[c] for c in Y.index]); V = V / V.max()
fx = lambda k: np.array([np.polyfit(x[np.isfinite(y) & k], y[np.isfinite(y) & k], 1)[0] for y in Yv]); rs = []; half = []
for _ in range(400): h = np.isin(ch, rng.permutation(uc)[: len(uc) // 2]); e1, e2 = fx(h), fx(~h); e1 = e1 - e1.mean(); rs.append(np.corrcoef(I.loo(V, e1)[0] @ e1, e2)[0, 1]); half.append(np.corrcoef(e1, e2)[0, 1])
rs = np.array(rs); R(test="M4: r over 400 single splits", species=len(Y), r=rs.mean(), sd_single=rs.std(), sd_mean_of_20=rs.std() / 20 ** .5, sd_mean_of_10=rs.std() / 10 ** .5, half_genome_r=float(np.mean(half)))
pd.DataFrame(out).to_csv("tables/mammal_followups.csv", index=False)
