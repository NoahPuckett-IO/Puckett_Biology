"""159_fungal_exception.py -- final look at the one failed set (fungi, frozen U1 = -0.078). Exploratory, after the outcome; no new data.
1 exact two-sided sign-flip P for U1 (chromosome signs flipped independently within pairs: the null of no coordination).
2 pipeline-calibrated null: positions u permuted within each pair x chromosome before slopes are fitted (U3 repeated 500 times), so the real region-length noise, gene counts and chromosome numbers are kept and any bias of the pipeline shows as a non-zero centre.
3 per-pair contributions and leave-one-pair-out range.
4 signal to noise: per chromosome |slope| / SE, and the share of chromosomes with |t| > 2, for fungi and for every gene-based set whose frames are stored; and regions per chromosome.
5 how negative can chance make a set this size: share of the pipeline null at or below -0.078.
Writes tables/fungal_exception.csv and tables/fungal_pairs.csv."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); S = importlib.import_module("pairwise").S; rng = np.random.default_rng(159); out = []
R = lambda **k: (out.append(k), print({a: (round(float(b), 4) if isinstance(b, (float, np.floating)) else b) for a, b in k.items()}, flush=True))
F = pd.read_pickle("inputs/frames_fungi.pkl"); col = ["pair", "chrom", "d"]; B = M85.standard(M85.slopes(F)); o = S.test(B[col], B=10, seed=1)["coordination"]
coord = lambda G: sum((x.sum() ** 2 - (x ** 2).sum()) / (len(x) - 1) for x in G) / sum(len(x) for x in G)
Z = [h.d.values / np.sqrt(np.mean(h.d.values ** 2)) for _, h in B.groupby("pair")]; o2 = coord(Z)
nu = np.array([coord([z * rng.choice([-1, 1], len(z)) for z in Z]) for _ in range(20000)])
R(test="U1 recomputed", coordination=o, coordination_unit_scale=o2, pairs=len(Z), chromosomes=int(sum(map(len, Z))), p_one_sided_upper=float((1 + np.sum(nu >= o2)) / 20001), p_two_sided=float((1 + np.sum(np.abs(nu) >= abs(o2))) / 20001), p_lower=float((1 + np.sum(nu <= o2)) / 20001))
pn = []
for _ in range(500):
    f = F.copy(); f["u"] = f.groupby(["pair", "c"]).u.transform(lambda s: rng.permutation(s.values)); pn.append(S.test(M85.standard(M85.slopes(f))[col], B=10, seed=1)["coordination"])
pn = np.array(pn); R(test="pipeline null (positions permuted within chromosome, 500)", mean=pn.mean(), sd=pn.std(), q025=np.percentile(pn, 2.5), q975=np.percentile(pn, 97.5), share_at_or_below_observed=float(np.mean(pn <= o)), p_two_sided=float((1 + np.sum(np.abs(pn - pn.mean()) >= abs(o - pn.mean()))) / 501))
rows = []
for k, h in B.groupby("pair"):
    z = h.d.values / np.sqrt(np.mean(h.d.values ** 2)); rows.append(dict(pair=k, chromosomes=len(z), contribution=(z.sum() ** 2 - (z ** 2).sum()) / (len(z) - 1), positive_shifts=int((h.d > 0).sum()), regions=int((F.pair == k).sum())))
P = pd.DataFrame(rows); P.to_csv("tables/fungal_pairs.csv", index=False)
loo = [coord([z for j, z in enumerate(Z) if j != i]) for i in range(len(Z))]
R(test="per pair", pairs_negative=int((P.contribution < 0).sum()), pairs_positive=int((P.contribution > 0).sum()), most_negative_share_of_sum=float(P.contribution.min() / P.contribution.sum()) if P.contribution.sum() else np.nan, leave_one_out_min=min(loo), leave_one_out_max=max(loo), median_chromosomes=P.chromosomes.median())
sets = pd.read_pickle("inputs/frames_all.pkl"); sets.update({k: pd.read_pickle(f"inputs/frames_{k}.pkl") for k in ("sharks", "reptiles3", "amphibians3", "invertebrates")}); sets["fungi"] = F
for g, f in sets.items():
    b = M85.slopes(f); t = b.pos / np.sqrt(b.v); n = f.groupby(["pair", "c"]).size()
    R(test="signal to noise", set=g, chromosomes=len(b), median_abs_t=float(np.median(np.abs(t))), share_abs_t_over_2=float(np.mean(np.abs(t) > 2)), median_regions_per_chromosome=float(n.median()), median_chromosomes_per_pair=float(b.groupby("pair").size().median()))
pd.DataFrame(out).to_csv("tables/fungal_exception.csv", index=False)
# 6 how many pairs contribute negatively, against the same sign-flip null (under no coordination most pairs are negative anyway, because (sum z)^2 is skewed)
neg = lambda G: sum(((z.sum() ** 2 - (z ** 2).sum()) < 0) for z in G); r6 = np.random.default_rng(160); nl = np.array([neg([z * r6.choice([-1, 1], len(z)) for z in Z]) for _ in range(20000)]); on = neg(Z)
pd.DataFrame([dict(test="pairs with negative contribution", observed=on, null_mean=nl.mean(), p_upper=((nl >= on).sum() + 1) / 20001)]).to_csv("tables/fungal_sign_count.csv", index=False); print("negative pairs", on, "null mean", round(nl.mean(), 2))
