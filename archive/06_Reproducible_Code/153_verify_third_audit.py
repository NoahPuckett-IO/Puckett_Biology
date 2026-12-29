"""153_verify_third_audit.py -- independent checks of the third AI audit (00_NEXT_AUDIT), written without its code. All from stored window tables; no network.
1 Bootstrap defect: on synthetic data with KNOWN sampling distribution, compare the spread of the 151-style bootstrap (pair IDs drawn with replacement, then isin, so duplicates collapse) with a correct one (repeated pairs kept) and with the true spread over fresh datasets. Then both versions on the real bird T-minus-I contrast.
2 Holm: own implementation against a brute-force definition on random inputs.
3 Power of the mammal M1 test at raw 0.05 and at 0.05/3 (the strictest Holm step), exact sign-flip test per dataset, one-factor model with heavy-tailed pair effects (as 149), 22 chromosomes.
4 Controls: each same-species pair alone, for net and loss; magnitude of net values; which windows drive the mouse pair.
5 Pseudocount: coordination produced by a PURE rate difference (constant share per pair, observed local totals, pseudocount 500); and a conditional null: lossX resampled as Beta(p_pair, kappa) x observed total, kappa from the data, then the frozen statistic recomputed.
6 Matched ends: high- and low-coordinate end contrasts on the same chromosomes."""
import importlib, numpy as np, pandas as pd, itertools, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test"); S = N2.S; rng = np.random.default_rng(153); out = []
R = lambda **k: (out.append(k), print({a: (round(float(b), 5) if isinstance(b, (float, np.floating)) else b) for a, b in k.items()}, flush=True))
def coord_rows(G): return sum((x.sum() ** 2 - (x ** 2).sum()) / (len(x) - 1) for x in G) / sum(len(x) for x in G)
def unitize(B): return {k: h.d.values / np.sqrt(np.mean(h.d.values ** 2)) for k, h in B.groupby("pair") if np.any(h.d.values)}
def boot(A, Bd, draws, keep_duplicates):
    ks = sorted(set(A) & set(Bd)); res = []
    for idx in draws:
        sel = [ks[i] for i in idx] if keep_duplicates else [k for k in ks if k in {ks[i] for i in idx}]
        res.append(coord_rows([A[k] for k in sel]) - coord_rows([Bd[k] for k in sel]))
    return np.array(res)
# 1 synthetic truth
def synth(n=14, c=22):
    t = rng.standard_t(3, n); r = np.clip(.08 * t ** 2 / np.mean(t ** 2), 0, .95); f = rng.standard_normal(n)
    A = {k: np.sqrt(r[k]) * f[k] + np.sqrt(1 - r[k]) * rng.standard_normal(c) for k in range(n)}; Bd = {k: rng.standard_normal(c) for k in range(n)}; return A, Bd
true = [];  sd_bug = []; sd_ok = []
for rep in range(200):
    A, Bd = synth(); true.append(coord_rows(list(A.values())) - coord_rows(list(Bd.values())))
    if rep < 60: dr = rng.integers(0, 14, (400, 14)); sd_bug.append(boot(A, Bd, dr, False).std()); sd_ok.append(boot(A, Bd, dr, True).std())
R(check="1 bootstrap, synthetic", what="true SD of the contrast over fresh datasets", value=np.std(true)); R(check="1 bootstrap, synthetic", what="mean bootstrap SD, duplicates collapsed (151)", value=np.mean(sd_bug)); R(check="1 bootstrap, synthetic", what="mean bootstrap SD, duplicates kept (corrected)", value=np.mean(sd_ok))
D = pd.read_csv("tables/nets_pair_windows.csv.gz"); Q, K = D[~D.control], D[D.control]
def contrast(D, col, kind):
    P = D.pivot_table(index=["pair", "chrom"], columns="u", values=col).dropna(); d = (P[0.] + P[1.]) / 2 - P[.5] if kind == "T" else ((P[.25] + P[.75]) / 2 - P[.5] if kind == "I" else (P[1.] - P[.5] if kind == "high" else P[0.] - P[.5]))
    return pd.DataFrame(dict(pair=P.index.get_level_values(0), chrom=P.index.get_level_values(1), d=d.values))
Tb, Ib = unitize(contrast(Q, "loss", "T")), unitize(contrast(Q, "loss", "I")); dr = rng.integers(0, len(Tb), (4000, len(Tb)))
for keep in (False, True): b = boot(Tb, Ib, dr, keep); R(check="1 bootstrap, birds T minus I", what="duplicates kept" if keep else "duplicates collapsed (151)", value=coord_rows(list(Tb.values())) - coord_rows(list(Ib.values())), lo=np.percentile(b, 2.5), hi=np.percentile(b, 97.5), tail=(1 + np.sum(b <= 0)) / 4001)
# 2 Holm
def holm(p): p = np.asarray(p, float); o = np.argsort(p); m = len(p); adj = np.maximum.accumulate((m - np.arange(m)) * p[o]).clip(max=1); r = np.empty(m); r[o] = adj; return r
def holm_brute(p, a):  # reject set by the step-down definition
    o = np.argsort(p); rej = np.zeros(len(p), bool)
    for i, j in enumerate(o):
        if p[j] <= a / (len(p) - i): rej[j] = True
        else: break
    return rej
ok = all(np.array_equal(holm(p) <= a, holm_brute(p, a)) for p in rng.random((5000, 3)) ** 3 for a in (.05, .01))
R(check="2 Holm", what="own adjusted P agree with step-down definition on 5,000 random triples", value=float(ok)); R(check="2 Holm", what="example (0.03, 0.001, 0.02)", value=str(np.round(holm([.03, .001, .02]), 4)))
# 3 power, exact sign-flip per dataset
def power(rho, n, c=22, sims=600, flips=2000, alphas=(.05, .05 / 3)):
    hit = np.zeros(len(alphas))
    for _ in range(sims):
        t = rng.standard_t(3, n); r = np.clip(rho * t ** 2 / np.mean(t ** 2), 0, .95); X = np.sqrt(r)[:, None] * rng.standard_normal((n, 1)) + np.sqrt(1 - r)[:, None] * rng.standard_normal((n, c)); X = X / np.sqrt((X ** 2).mean(1, keepdims=True))
        st = lambda Y: (((Y.sum(-1)) ** 2 - (Y ** 2).sum(-1)) / (c - 1)).sum(-1) / (n * c); o = st(X); sg = rng.choice([-1., 1.], (flips, n, c)); nu = st(X[None] * sg); p = (1 + np.sum(nu >= o)) / (flips + 1); hit += np.array([p < a for a in alphas])
    return hit / sims
for rho in (0., .049, .085, .15):
    for n in (14, 18): pw = power(rho, n); R(check="3 power, exact sign flips, 22 chromosomes", what=f"rho {rho}, {n} pairs", value=pw[0], at_holm_strictest=pw[1])
# 4 controls
for (a, b), h in K.groupby(["a", "b"]):
    for col in ("net", "loss"): r = S.test(N2.shifts(h, col), B=10000, seed=1); R(check="4 controls", what=f"{a}/{b} {col}", value=r["coordination"], p=r["p"], chromosomes=r["chromosomes"])
    R(check="4 controls", what=f"{a}/{b} median |net| per window", value=float(h.net.abs().median()), birds=float(Q.net.abs().median()))
    for u in (0., 1.): r = S.test(contrast(h, "net", "high" if u == 1. else "low").assign(pair=0), B=4000, seed=1); R(check="4 controls", what=f"{a}/{b} net, end {u} minus centre", value=r.get("coordination", np.nan), p=r.get("p", np.nan))
# 5 pseudocount
d = Q.copy(); T_ = d.lossX + d.lossY; p0 = d.groupby("pair").lossX.transform("sum") / T_.groupby(d.pair).transform("sum"); d2 = d.assign(loss=np.log((p0 * T_ + 500) / ((1 - p0) * T_ + 500)))
r = S.test(N2.shifts(d2, "loss"), B=10000, seed=1); R(check="5 pseudocount", what="coordination from a pure rate difference (constant share, observed totals)", value=r["coordination"], p=r["p"])
f = (d.lossX / T_.where(T_ > 0)); kap = []
for k, h in d.assign(f=f).groupby("pair"):
    v = h.f.dropna(); m = v.mean(); var = v.var(); kap.append(max(m * (1 - m) / max(var, 1e-6) - 1, .5))
kap = pd.Series(kap, index=sorted(d.pair.unique())); obs = S.test(N2.shifts(Q, "loss"), B=10, seed=1)["coordination"]; nu = []
for i in range(400):
    a_ = (p0 * d.pair.map(kap)).values; b_ = ((1 - p0) * d.pair.map(kap)).values; s = rng.beta(np.maximum(a_, 1e-3), np.maximum(b_, 1e-3)); x = s * T_.values
    nu.append(S.test(N2.shifts(d.assign(loss=np.log((x + 500) / (T_.values - x + 500))), "loss"), B=10, seed=1)["coordination"])
nu = np.array(nu); R(check="5 pseudocount", what="conditional null: Beta split of observed totals, constant share per pair (kappa from data, conservative)", value=obs, null_mean=nu.mean(), null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= obs)) / 401, median_kappa=float(kap.median()))
# 6 matched ends
H, L = contrast(Q, "loss", "high"), contrast(Q, "loss", "low"); m = H.merge(L, on=["pair", "chrom"], suffixes=("H", "L"))
for lab, col in (("high-coordinate end", "dH"), ("low-coordinate end", "dL")): r = S.test(m.rename(columns={col: "d"})[["pair", "chrom", "d"]], B=10000, seed=1); R(check="6 matched ends", what=lab, value=r["coordination"], p=r["p"], chromosomes=r["chromosomes"])
pd.DataFrame(out).to_csv("tables/third_audit_verification.csv", index=False)
