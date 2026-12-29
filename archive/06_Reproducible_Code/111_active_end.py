"""111_active_end.py -- EXPLORATORY, on the FIRST sets of fishes, birds and mammals only (second sets, squamates, amphibians, sharks and reptiles are kept closed for a frozen test).
A. Calibration of 110: a shared shift is added to real, sign-scrambled residuals, (i) at both ends, (ii) at one end of each chromosome. Does Q come out as 1 and 0?
B. Which end changes? Response of a half = its shift x mean shift of the OTHER chromosomes of the pair. Difference of the two halves (end X minus end Y), related to (1) how much longer regions are near X than near Y in BOTH species (sparse genes: the usual mark of pericentromeric DNA), (2) the same end in homologous chromosomes of other, independent species pairs."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); T = importlib.import_module("110_two_ends"); rng = np.random.default_rng(0)
def responses(F):
    """one row per chromosome and pair: d0, d1 (scaled half shifts), m (mean shift of the other chromosomes), s (static: mean log region length in the outer 40% of half 0 minus half 1), end densities"""
    B = T.half_slopes(F); w = B.pivot_table(index=["pair", "chrom"], columns="half", values="d"); w.columns = ["d0", "d1"]; w = w.reset_index(); t = w.groupby("pair"); a = w.d0 + w.d1; n = t.pair.transform("size"); w["m"] = (a.groupby(w.pair).transform("sum") - a) / (2 * (n - 1)); e = F[F.u < .2]; s = e.groupby(["pair", "c", "half"]).ll.mean().unstack(); s = (s[0] - s[1]).rename("s").reset_index().rename(columns={"c": "chrom"}); w = w.merge(s, on=["pair", "chrom"], how="left"); w["n"] = n; w["diff"] = (w.d0 - w.d1) * w.m; return w
def static_test(w, B=5000, seed=0):
    """mean of sign(static) x (response of the sparse end minus response of the dense end); null: swap the two halves of chromosomes"""
    q = w.dropna(subset=["s"]); r = np.random.default_rng(seed); g = np.sign(q.s.values); sp, de = np.where(g > 0, q.d0, q.d1) * q.m, np.where(g > 0, q.d1, q.d0) * q.m; k = q.groupby("pair").ngroup().values; K = k.max() + 1; o = np.mean(sp - de); nul = np.array([np.mean((sp - de) * r.choice([-1, 1], len(q))) for _ in range(B)]); S, D, N = np.bincount(k, sp, K), np.bincount(k, de, K), np.bincount(k, minlength=K); i = r.integers(0, K, (B, K)); f = lambda X: np.percentile(X[i].sum(1) / N[i].sum(1), [2.5, 97.5]); return dict(pairs=K, chromosomes=len(q), sparse_end=S.sum() / N.sum(), sparse_lo=f(S)[0], sparse_hi=f(S)[1], dense_end=D.sum() / N.sum(), dense_lo=f(D)[0], dense_hi=f(D)[1], difference=o, diff_lo=f(S - D)[0], diff_hi=f(S - D)[1], p_two_sided=(1 + np.sum(np.abs(nul) >= abs(o))) / (B + 1))
if __name__ == "__main__":
    FR = pd.read_pickle("inputs/frames_halves.pkl"); V = ["fishes", "birds", "mammals"]; rows = []
    print("A. calibration")
    for mode in ("both ends", "one end", "none"):
        Q = []
        for rep in range(40):
            X = []
            for g in V:
                F = FR[g].copy(); F["r"] = F.z - F.groupby(["pair", "c", "half"]).z.transform("mean"); F["r"] *= rng.choice([-1, 1], F.groupby(["pair", "c", "half"]).ngroups)[F.groupby(["pair", "c", "half"]).ngroup()]; sd = F.groupby("pair").r.transform("std"); S = pd.Series(rng.standard_t(3, F.pair.max() + 1)).reindex(F.pair).values * .6 * sd; one = rng.integers(0, 2, F.groupby(["pair", "c"]).ngroups)[F.groupby(["pair", "c"]).ngroup()]; on = 1. if mode == "both ends" else (F.half == one).astype(float) * 2 if mode == "one end" else 0.; F["z"] = F.r + S * on * (1 - 2 * F.u - .5); X += T.parts(T.half_slopes(F))
            wi, ac, n = T.stat(X); Q.append((np.average(wi, weights=n), np.average(ac, weights=n)))
        Q = np.array(Q); rows.append(dict(mode=mode, within=Q[:, 0].mean(), across=Q[:, 1].mean(), Q=Q[:, 0].mean() / Q[:, 1].mean())); print(mode, "within %.3f across %.3f Q %.2f" % (Q[:, 0].mean(), Q[:, 1].mean(), Q[:, 0].mean() / Q[:, 1].mean()))
    pd.DataFrame(rows).to_csv("tables/two_ends_calibration.csv", index=False); print("B. static mark: sparse against dense end"); out = []
    for g in V + ["lep", "plants", "insects"]: r = static_test(responses(FR[g])); out.append(dict(group=g, **r)); print(g, {a: round(float(b), 4) for a, b in r.items()})
    r = static_test(pd.concat([responses(FR[g]).assign(pair=lambda d: d.pair + 1000 * i) for i, g in enumerate(V)])); out.append(dict(group="fishes + birds + mammals", **r)); print("pooled", {a: round(float(b), 4) for a, b in r.items()}); pd.DataFrame(out).to_csv("tables/active_end_static.csv", index=False)
