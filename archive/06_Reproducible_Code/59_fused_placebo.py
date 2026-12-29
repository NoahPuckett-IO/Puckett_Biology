"""59_fused_placebo.py -- EXPLORATORY placebo for 54: cut UNFUSED moth and butterfly chromosomes into two pretend blocks at 30 to 70% of their regions, give each block its own pretend ancestral position, and run the same within-block regression. A sound method gives a clear response to current position and none to the pretend ancestral one. Also repeats the real test with long-contig assemblies only and without each fusion or pair in turn."""
import importlib, numpy as np, pandas as pd, warnings, io, contextlib; warnings.filterwarnings("ignore"); src = open("54_fused_ends.py").read()
with contextlib.redirect_stdout(io.StringIO()): exec(src[:src.index('out = []; anc_f')])
rng = np.random.default_rng(1); pl = []
for k, (a, b, t) in enumerate(pr):
    if k not in R.index: continue
    i, j = ix[a], ix[b]; g = pd.DataFrame(dict(c=K[i].astype(object), d=K[j].astype(object), z=lw[j] - lw[i], mid=MID[i], raw=MID[i], u=((pos[i] + pos[j]) / 2).astype(float), ll=(lw[i] + lw[j]) / 2)); g = g[g.c.notna() & g.d.notna() & np.isfinite(g.z) & np.isfinite(g.mid)]
    for c, h in g.groupby("c"):
        h = h[h.d == h.d.mode()[0]].sort_values("mid")
        if len(anc.get((a, c), {})) != 1 or len(h) < 24: continue
        h = h.assign(z=h.z.clip(*np.percentile(h.z, [5, 95]))); cut = h.mid.quantile(rng.uniform(.3, .7)); bl = (h.mid > cut).values; w = np.empty(len(h))
        for q in (False, True): y = h.mid.values[bl == q]; x = (y - y.min()) / max(np.ptp(y), 1); w[bl == q] = np.minimum(x, 1 - x)
        D = [pd.Series(v).groupby(bl).transform(lambda x: x - x.mean()).values for v in (h.z.values, h.ll.values, h.u.values, w)]; M = np.c_[D[1], -2 * D[2], -2 * D[3]]; s = np.linalg.lstsq(M, D[0], rcond=None)[0]; cv = np.linalg.inv(M.T @ M); n_ = R.loc[k]; own = U_[(k, c)] if "U_" in globals() and (k, c) in U_ else np.nan; pl.append((k, c, s[1], s[2], cv[1, 1], cv[2, 2]))
pl = pd.DataFrame(pl, columns="pair chrom cur anc vcur vanc".split()); u = pd.DataFrame(free, columns=["pair", "chrom", "s"]).set_index(["pair", "chrom"]).s; key = pd.MultiIndex.from_frame(pl[["pair", "chrom"]]); own = u.reindex(key).values; m = pl.pair.map(R["mean"]).values; n = pl.pair.map(R["size"]).values; oth = np.where(np.isfinite(own), (m * n - own) / (n - 1), m); pl["s"] = oth * pl.pair.map(tau2 / (tau2 + R.se2)).values; rows = []
def est(h, v): return np.sum(h.s * h[v] / h["v" + v]) / np.sum(h.s ** 2 / h["v" + v])
def ci(h, v): G_ = [x for _, x in h.groupby("pair")]; return np.percentile([est(pd.concat([G_[i] for i in rng.integers(0, len(G_), len(G_))]), v) for _ in range(300)], [2.5, 97.5])
def add(lab, h):
    for v in ("cur", "anc"): lo, hi = ci(h, v); rows.append(dict(test=lab, position=v, response=est(h, v), lo=lo, hi=hi, n=len(h), pairs=h.pair.nunique())); print(lab, v, "%.2f (%.2f to %.2f) n %d" % (rows[-1]["response"], lo, hi, len(h)), flush=True)
add("placebo cuts in unfused chromosomes", pl); add("real fusions", F); q = {k: min(X.n50.get(a, 0), X.n50.get(b, 0)) for k, (a, b, t) in enumerate(pr)}; add("real fusions, contig N50 of 5 Mb or more", F[F.pair.map(q) >= np.log10(5e6)])
l1 = [est(F[F.merians != x], "cur") for x in F.merians.unique()]; l2 = [est(F[F.pair != x], "cur") for x in F.pair.unique()]; l3 = [est(F[F.pair != x], "anc") for x in F.pair.unique()]; print("leave one fusion type out: current %.2f to %.2f | leave one pair out: current %.2f to %.2f, ancestral %.2f to %.2f" % (min(l1), max(l1), min(l2), max(l2), min(l3), max(l3)))
rows.append(dict(test="leave one pair out, range", position="cur", lo=min(l2), hi=max(l2))); rows.append(dict(test="leave one pair out, range", position="anc", lo=min(l3), hi=max(l3))); pd.DataFrame(rows).to_csv("tables/fused_placebo.csv", index=False)
