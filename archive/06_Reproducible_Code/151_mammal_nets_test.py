"""151_mammal_nets_test.py summarise|design|open -- FROZEN mammal alignment test (FROZEN_PLAN_MAMMAL_ALIGNMENTS.md). Measures per window exactly as 132 (parse, compare, single, shifts). Pairs and roles from tables/mammal_selection.csv (written by 150 before any window is read).
Tests: M1 loss agreement; M2a terminal contrast T = (w0 + w1)/2 - w(1/2) agreement; M2b T against the interior contrast I = (w(1/4) + w(3/4))/2 - w(1/2); M2c agreement of I; M3 net agreement (reported, with control); M4 inheritance of the alignment index across chromosome halves (132.inherit logic on the mammal tree); M5 alignment index against gene-based index (tables/trait_species.csv, mammal sets); M6 larger against smaller chromosomes."""
import importlib, sys, os, numpy as np, pandas as pd, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); S = N2.S; I = importlib.import_module("124_core"); IN = "inputs/nets_mammals"
def summarise():
    sel = pd.read_csv("tables/mammal_selection.csv"); P = {}; rows = []; one = []
    for a in sorted(set(sel.a) | set(sel.b)):
        f = f"{IN}/{a}.pkl"
        for f in (f"{IN}/{a}.pkl", f"{IN}/{a}_b.pkl"):
            if os.path.exists(f): P.setdefault(a, {}).update({(c, u): N2.parse(s, D) for c, s, u, tr, D in pd.read_pickle(f) if len(D) and not tr})
        for (c, u), v in P.get(a, {}).items():
            r = N2.single(v); one.append(dict(code=a, chrom=c, u=u, **r)) if r else None
    for k, r in enumerate(sel.itertuples()):
        if r.a not in P or r.b not in P: continue
        for q in sorted(set(P[r.a]) & set(P[r.b])):
            x = N2.compare(P[r.a][q], P[r.b][q])
            if x: rows.append(dict(pair=k, a=r.a, b=r.b, time=r.time, control=r.role == "control", chrom=q[0], u=q[1], **x))
    pd.DataFrame(rows).to_csv("tables/mammal_pair_windows.csv.gz", index=False); pd.DataFrame(one).to_csv("tables/mammal_species_windows.csv.gz", index=False)
def contrast(D, col, kind):
    P = D.pivot_table(index=["pair", "chrom"], columns="u", values=col); P = P.dropna(); d = (P[0.] + P[1.]) / 2 - P[.5] if kind == "T" else (P[.25] + P[.75]) / 2 - P[.5]
    B = pd.DataFrame(dict(pair=P.index.get_level_values(0), chrom=P.index.get_level_values(1), d=d.values)); return B[B.groupby("pair").d.transform("size") >= 8]
def norm(B): return [x / np.sqrt(np.mean(x ** 2)) for _, h in B.groupby("pair") for x in [h.d.values] if np.any(x)]
def coord(G): return sum((x.sum() ** 2 - (x ** 2).sum()) / (len(x) - 1) for x in G) / sum(map(len, G))
def T_vs_I(Q, rng, R=4000):
    a, b = contrast(Q, "loss", "T"), contrast(Q, "loss", "I"); m = a.merge(b, on=["pair", "chrom"], suffixes=("T", "I")); prs = m.pair.unique(); f = lambda ps: coord(norm(m[m.pair.isin(ps)].rename(columns={"dT": "d"}))) - coord(norm(m[m.pair.isin(ps)].rename(columns={"dI": "d"})))
    o = f(prs); bs = np.array([f(rng.choice(prs, len(prs))) for _ in range(R)]); return dict(difference=o, lo=np.percentile(bs, 2.5), p=(1 + np.sum(bs <= 0)) / (R + 1))
def inherit(rng, R=2000, B=20):
    D = pd.read_csv("tables/mammal_species_windows.csv.gz"); sel = pd.read_csv("tables/mammal_selection.csv"); D = D[D.code.isin(sel[sel.role == "test"][["a", "b"]].values.ravel())]; A = pd.read_csv("tables/mammal_assemblies.csv").set_index("code").species
    D["w"] = D.chrom + "_" + D.u.astype(str); W = D.pivot(index="code", columns="w", values="size"); W = W.loc[W.notna().mean(1) > .6, W.notna().mean() > .6]; Y = W.sub(W.mean(1), axis=0); Y = Y - Y.mean(); ch = np.array([c.split("_")[0] for c in W.columns]); x = np.array([2 * abs(float(c.split("_")[1]) - .5) for c in W.columns])
    T = S.TREES["mammals"](); V = T.vcv([A[c] for c in W.index]); V = V / V.max(); uc = np.unique(ch); P0 = np.array([rng.permutation(len(W)) for _ in range(R)]); o = []; nu = []
    ix = lambda m: np.array([np.polyfit(x[np.isfinite(y) & m], y[np.isfinite(y) & m], 1)[0] if (np.isfinite(y) & m).sum() > 8 else np.nan for y in Y.values])
    for _ in range(B):
        h = np.isin(ch, rng.permutation(uc)[: len(uc) // 2]); e1, e2 = ix(h), ix(~h); e1 = e1 - e1.mean(); K = I.loo(V, e1)[0]; c = lambda A_, B_: (lambda a, b: (a * b).sum(-1) / np.sqrt((a * a).sum(-1) * (b * b).sum(-1)))(A_ - A_.mean(-1, keepdims=True), B_ - B_.mean(-1, keepdims=True)); o.append(c(K @ e1, e2)); nu.append(c(e1[P0] @ K.T, e2[P0]))
    nu = np.mean(nu, 0); full = ix(np.ones(len(x), bool)); return dict(species=len(W), r=np.mean(o), null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= np.mean(o))) / (R + 1)), pd.Series(full, index=[A[c] for c in W.index])
if __name__ == "__main__":
    if sys.argv[1] == "summarise": summarise(); sys.exit()
    D = pd.read_csv("tables/mammal_pair_windows.csv.gz"); Q, K = D[~D.control], D[D.control]; B0 = N2.shifts(Q, "loss"); print("test pairs", Q.pair.nunique(), "usable", B0.pair.nunique(), "control pairs", K.pair.nunique())
    if sys.argv[1] != "open": sys.exit()
    rng = np.random.default_rng(2026); rows = []; add = lambda **k: (rows.append(k), print({a: (round(float(v), 4) if isinstance(v, (float, np.floating)) else v) for a, v in k.items()}, flush=True))
    for lab, X in (("control", K), ("test", Q)):
        for col in ("loss", "net", "gain"): b = N2.shifts(X, col); add(test=("C " if lab == "control" else "M1 " if col == "loss" else "M3 " if col == "net" else "gain ") + col, **(S.test(b, B=10000, seed=1) if len(b) else {}))
        b = contrast(X, "loss", "T"); add(test=("C" if lab == "control" else "M2a") + " terminal loss contrast", **(S.test(b, B=10000, seed=1) if len(b) else {}))
        b = contrast(X, "loss", "I"); add(test=("C" if lab == "control" else "M2c") + " interior loss contrast", **(S.test(b, B=10000, seed=1) if len(b) else {}))
    add(test="M2b terminal minus interior agreement", **T_vs_I(Q, rng))
    r, idx = inherit(rng); add(test="M4 inheritance across chromosome halves", **r)
    E = pd.read_csv("tables/trait_species.csv"); E = E[E.group.isin(["mammals", "mammals_new"])].groupby("species").E.mean(); k = idx.index.intersection(E.index)
    if len(k) >= 6: a, b = idx[k].values, E[k].values; o = np.corrcoef(a, b)[0, 1]; nu = [np.corrcoef(rng.permutation(a), b)[0, 1] for _ in range(10000)]; add(test="M5 alignment index against gene-based index", r=o, species=len(k), p=(1 + np.sum(np.array(nu) >= o)) / 10001)
    else: add(test="M5 alignment index against gene-based index", species=len(k))
    L = {**N2.N.HG, **importlib.import_module("150_mammal_nets_download").HG2}; big = sorted(L, key=L.get)[-8:]; small = sorted(L, key=L.get)[:8]; f = lambda ps: coord(norm(B0[B0.pair.isin(ps) & B0.chrom.isin(big)])) - coord(norm(B0[B0.pair.isin(ps) & B0.chrom.isin(small)])); prs = B0.pair.unique(); o = f(prs); bs = np.array([f(rng.choice(prs, len(prs))) for _ in range(4000)]); add(test="M6 larger minus smaller chromosomes", difference=o, p=(1 + np.sum(bs <= 0)) / 4001)
    pd.DataFrame(rows).to_csv("tables/mammal_test.csv", index=False)
