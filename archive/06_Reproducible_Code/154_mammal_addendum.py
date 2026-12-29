"""154_mammal_addendum.py selftest | check | after -- corrections to the frozen mammal test, adopted BEFORE any mammal outcome exists (FROZEN_PLAN_MAMMAL_ALIGNMENTS_ADDENDUM.md). The frozen scripts 150 and 151 are not changed and are still run; this script runs beside them and its results are reported side by side, labelled "corrected".
check (after 151 summarise, before 151 open): completeness and eligibility. For every assembly in tables/mammal_selection.csv: both stage files exist; every planned window is present (a window missing from a file = missing request; present with no rows = valid empty alignment); no duplicate species across test pairs; controls are same-species; dog, mouse and rat are not test species; pair rows in mammal_pair_windows match the selection. Usable counts for M1 and M2a must be >= 10 test pairs and >= 3 control pairs. Writes tables/mammal_check.csv and stops (exit 2) if ineligible.
after (after 151 open): (1) controls first: if 'C loss' or 'C terminal loss contrast' is missing or has P < 0.05, every mammal LOSS claim is void and this is printed first; (2) Holm over M1, M2a, M4 (raw P from mammal_test.csv) reported beside the raw P; (3) M2b and M6 recomputed with a pair bootstrap that keeps repeated pairs (151 collapses them), 20,000 draws; (4) M2a split into its two ends on matched chromosomes; (5) M4 sensitivity: the tree weight h refitted in every permutation, one permutation per draw shared by all splits; (6) calibrated null for M1 and M2a (shares permuted within pair and quintile of local total; 155); (7) scale of each control pair. Writes tables/mammal_addendum.csv.
selftest: synthetic data only."""
import sys, os, importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore")
def holm(p):
    p = np.asarray(p, float); o = np.argsort(p); m = len(p); adj = np.maximum.accumulate((m - np.arange(m)) * p[o]).clip(max=1); r = np.empty(m); r[o] = adj; return r
def coord(G): return sum((x.sum() ** 2 - (x ** 2).sum()) / (len(x) - 1) for x in G) / sum(len(x) for x in G)
def unitize(B, chroms=None):
    if chroms is not None: B = B[B.chrom.isin(chroms)]
    return {k: h.d.values / np.sqrt(np.mean(h.d.values ** 2)) for k, h in B.groupby("pair") if len(h) >= 2 and np.any(h.d.values)}
def paired_boot(A, Bd, R=20000, seed=2027):
    ks = sorted(set(A) & set(Bd)); rng = np.random.default_rng(seed); o = coord([A[k] for k in ks]) - coord([Bd[k] for k in ks]); b = []
    for idx in rng.integers(0, len(ks), (R, len(ks))): s = [ks[i] for i in idx]; b.append(coord([A[k] for k in s]) - coord([Bd[k] for k in s]))
    b = np.array(b); return dict(pairs=len(ks), difference=o, lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5), tail=(1 + np.sum(b <= 0)) / (R + 1))
def contrast(D, col, kind):
    P = D.pivot_table(index=["pair", "chrom"], columns="u", values=col).dropna()
    d = {"T": (P[0.] + P[1.]) / 2 - P[.5], "I": (P[.25] + P[.75]) / 2 - P[.5], "high": P[1.] - P[.5], "low": P[0.] - P[.5]}[kind]
    return pd.DataFrame(dict(pair=P.index.get_level_values(0), chrom=P.index.get_level_values(1), d=d.values))
def calib(Q, kind, R=1000, seed=2027, strata=5):
    """calibrated null for the loss statistic (as 155): shares lossX/(lossX+lossY) permuted among windows of the same pair and the same quintile of local total; kind 'M1' = frozen shift statistic, 'M2a' = terminal contrast statistic"""
    N2 = importlib.import_module("132_nets_test"); S = N2.S; rng = np.random.default_rng(seed); Q = Q.reset_index(drop=True); T = (Q.lossX + Q.lossY).values.astype(float); f = np.where(T > 0, Q.lossX / np.where(T > 0, T, 1), np.nan)
    def stat(d):
        d = d.assign(loss=np.log((d.lossX + 500) / (d.lossY + 500)))
        if kind == "M1": return S.test(N2.shifts(d, "loss"), B=10, seed=1)["coordination"]
        b = contrast(d, "loss", "T"); b = b[b.groupby("pair").d.transform("size") >= 8]; return S.test(b, B=10, seed=1)["coordination"]
    groups = []
    for p, h in Q[T > 0].groupby("pair"): q = pd.qcut(T[h.index], strata, labels=False, duplicates="drop"); groups += [h.index[q == s].values for s in np.unique(q)]
    o = stat(Q); nu = []
    for _ in range(R):
        x = Q.lossX.values.astype(float).copy()
        for ii in groups: x[ii] = f[rng.permutation(ii)] * T[ii]
        nu.append(stat(Q.assign(lossX=x, lossY=T - x)))
    nu = np.array(nu); return dict(observed=o, null_mean=nu.mean(), null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= o)) / (R + 1))
def m4_refit(idx_fn, V, ch, uc, loo, rng, B=10, R=1000):
    """inheritance across chromosome halves with h refitted for every permutation; one permutation per draw shared by all splits"""
    n = V.shape[0]; P0 = np.array([rng.permutation(n) for _ in range(R)]); splits = [np.isin(ch, rng.permutation(uc)[: len(uc) // 2]) for _ in range(B)]; o = []; nu = np.zeros(R)
    c = lambda a, b: np.corrcoef(a, b)[0, 1]
    for h in splits:
        e1, e2 = idx_fn(h), idx_fn(~h); e1 = e1 - e1.mean(); o.append(c(loo(V, e1)[0] @ e1, e2))
        for j, p in enumerate(P0): y = e1[p]; nu[j] += c(loo(V, y)[0] @ y, e2[p]) / B
    r = float(np.mean(o)); return dict(r=r, null_95=float(np.percentile(nu, 95)), p=float((1 + np.sum(nu >= r)) / (R + 1)), finite=bool(np.isfinite(nu).all() and np.isfinite(o).all()))
def check(T="tables", IN="inputs/nets_mammals"):
    N1 = importlib.import_module("131_nets_download"); M = importlib.import_module("150_mammal_nets_download"); sel = pd.read_csv(f"{T}/mammal_selection.csv"); A = pd.read_csv(f"{T}/mammal_assemblies.csv").set_index("code").species; rows = []
    plan = {1: [(c, s, u) for c, s, u in N1.windows(N1.HG)], 2: [(c, s, u) for c, s, u in N1.windows(M.HG2)]}
    for a in sorted(set(sel.a) | set(sel.b)):
        for st_, suf in ((1, ""), (2, "_b")):
            f = f"{IN}/{a}{suf}.pkl"
            if not os.path.exists(f): rows.append(dict(assembly=a, stage=st_, file=False, windows=0, missing=len(plan[st_]), empty=0, truncated=0)); continue
            got = {(c, s): (tr, len(D)) for c, s, u, tr, D in pd.read_pickle(f)}; miss = sum((c, s) not in got for c, s, u in plan[st_])
            rows.append(dict(assembly=a, stage=st_, file=True, windows=len(got), missing=miss, empty=sum(v[1] == 0 for v in got.values()), truncated=sum(v[0] for v in got.values())))
    C = pd.DataFrame(rows); C.to_csv(f"{T}/mammal_check.csv", index=False); print(C.to_string()); bad = []
    t = sel[sel.role == "test"]; sp = [A.get(x) for x in t[["a", "b"]].values.ravel()]
    if len(sp) != len(set(sp)): bad.append("a species appears twice among test pairs")
    if set(sp) & {"Mus_musculus", "Rattus_norvegicus", "Canis_lupus"}: bad.append("mouse, rat or dog used as a test species")
    for r in sel[sel.role == "control"].itertuples():
        if A.get(r.a) != A.get(r.b): bad.append(f"control {r.a}/{r.b} is not same-species")
    if (C.missing > 0).any() or not C.file.all(): bad.append("missing files or windows (see mammal_check.csv)")
    D = pd.read_csv(f"{T}/mammal_pair_windows.csv.gz")
    for r in D[["pair", "a", "b", "control"]].drop_duplicates().itertuples():
        s = sel.iloc[r.pair]
        if (r.a, r.b, bool(r.control)) != (s.a, s.b, s.role == "control"): bad.append(f"pair row {r.pair} does not match the selection")
    N2 = importlib.import_module("132_nets_test")
    for lab, X, need in (("test", D[~D.control], 10), ("control", D[D.control], 3)):
        n1 = N2.shifts(X, "loss").pair.nunique(); b = contrast(X, "loss", "T"); n2 = b[b.groupby("pair").d.transform("size") >= 8].pair.nunique(); print(lab, "usable pairs: M1", n1, "M2a", n2)
        if min(n1, n2) < need: bad.append(f"{lab}: fewer than {need} usable pairs")
    print("ELIGIBLE" if not bad else "NOT ELIGIBLE: " + "; ".join(bad)); return not bad
def after(T="tables"):
    out = pd.read_csv(f"{T}/mammal_test.csv").set_index("test"); rows = []; add = lambda **k: (rows.append(k), print(k, flush=True))
    void = any(n not in out.index or not (out.loc[n, "p"] >= .05) for n in ("C loss", "C terminal loss contrast")); add(step="controls", loss_claims_void=void)
    labs = ["M1 loss", "M2a terminal loss contrast", "M4 inheritance across chromosome halves"]; p = out.loc[labs, "p"].values; h = holm(p)
    for l, a, b in zip(labs, p, h): add(step="primary", test=l, raw_p=a, holm_p=b, passes=bool(b < .05) and not (void and l != labs[2]))
    D = pd.read_csv(f"{T}/mammal_pair_windows.csv.gz"); Q = D[~D.control]; N2 = importlib.import_module("132_nets_test")
    for k in ("M1", "M2a"): add(step="calibrated null (loss claims need this P < 0.05 as well as the Holm-adjusted frozen P)", test=k, **calib(Q, k))
    for (a, b), h in D[D.control].groupby(["a", "b"]): add(step="control scale (secondary)", control=f"{a}/{b}", median_abs_loss=float(h.loss.abs().median()), median_abs_net=float(h.net.abs().median()), test_median_abs_loss=float(Q.loss.abs().median()), test_median_abs_net=float(Q.net.abs().median()))
    add(step="M2b corrected", **paired_boot(unitize(contrast(Q, "loss", "T")), unitize(contrast(Q, "loss", "I"))))
    B0 = N2.shifts(Q, "loss"); M = importlib.import_module("150_mammal_nets_download"); L = {**N2.N.HG, **M.HG2}; big, small = sorted(L, key=L.get)[-8:], sorted(L, key=L.get)[:8]
    add(step="M6 corrected", **paired_boot(unitize(B0, big), unitize(B0, small)))
    S = N2.S; H, Lo = contrast(Q, "loss", "high"), contrast(Q, "loss", "low"); m = H.merge(Lo, on=["pair", "chrom"], suffixes=("H", "L"))
    for lab, col in (("high-coordinate end", "dH"), ("low-coordinate end", "dL")): add(step="M2a by end (secondary)", end=lab, **S.test(m.rename(columns={col: "d"})[["pair", "chrom", "d"]], B=10000, seed=1))
    T151 = importlib.import_module("151_mammal_nets_test"); I = importlib.import_module("124_core"); W = pd.read_csv(f"{T}/mammal_species_windows.csv.gz"); sel = pd.read_csv(f"{T}/mammal_selection.csv"); Asp = pd.read_csv(f"{T}/mammal_assemblies.csv").set_index("code").species
    W = W[W.code.isin(sel[sel.role == "test"][["a", "b"]].values.ravel())]; W["w"] = W.chrom + "_" + W.u.astype(str); X = W.pivot(index="code", columns="w", values="size"); X = X.loc[X.notna().mean(1) > .6, X.notna().mean() > .6]; Y = X.sub(X.mean(1), axis=0); Y = Y - Y.mean()
    ch = np.array([c.split("_")[0] for c in X.columns]); x = np.array([2 * abs(float(c.split("_")[1]) - .5) for c in X.columns]); V = N2.S.TREES["mammals"]().vcv([Asp[c] for c in X.index]); V = V / V.max()
    idx = lambda m: np.array([np.polyfit(x[np.isfinite(y) & m], y[np.isfinite(y) & m], 1)[0] for y in Y.values])
    add(step="M4 sensitivity, h refitted per permutation", **m4_refit(idx, V, ch, np.unique(ch), I.loo, np.random.default_rng(2027)))
    pd.DataFrame(rows).to_csv(f"{T}/mammal_addendum.csv", index=False)
def selftest():
    assert np.allclose(holm([.03, .001, .02]), [.04, .003, .04]); assert np.allclose(holm([.5, .01, .2]), [.5, .03, .4])
    rng = np.random.default_rng(1); A = {k: rng.standard_normal(20) for k in range(12)}; Bd = {k: rng.standard_normal(20) for k in range(12)}; r = paired_boot(A, Bd, R=2000)
    assert r["pairs"] == 12 and r["lo"] < r["difference"] < r["hi"]
    s = [0, 0, 1]; assert np.isclose(coord([A[k] for k in s]), (2 * ((A[0].sum() ** 2 - (A[0] ** 2).sum()) / 19) + (A[1].sum() ** 2 - (A[1] ** 2).sum()) / 19) / 60), "repeated pairs must count twice"
    I = importlib.import_module("124_core"); n = 12; Z = rng.standard_normal((n, n)); V = Z @ Z.T / n + np.eye(n); V = V / V.max(); Yd = rng.standard_normal((n, 40)); ch = np.repeat(np.arange(8), 5)
    r = m4_refit(lambda m: Yd[:, m].mean(1), V, ch, np.unique(ch), I.loo, rng, B=2, R=50); assert r["finite"] and 0 < r["p"] <= 1
    rows = [dict(pair=p, chrom=f"chr{c}", u=u, lossX=float(rng.gamma(2, 5000)), lossY=float(rng.gamma(2, 5000))) for p in range(10) for c in range(1, 13) for u in (0., .25, .5, .75, 1.)]
    for k in ("M1", "M2a"): r = calib(pd.DataFrame(rows), k, R=40); assert 0 < r["p"] <= 1 and np.isfinite(r["null_mean"])
    print("selftest passed: Holm, repeated-pair bootstrap, M4 refit, calibrated null (synthetic only)")
if __name__ == "__main__":
    if sys.argv[1] == "selftest": selftest()
    elif sys.argv[1] == "check": sys.exit(0 if check() else 2)
    elif sys.argv[1] == "after": after()
