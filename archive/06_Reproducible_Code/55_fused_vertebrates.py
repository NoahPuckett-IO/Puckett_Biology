"""55_fused_vertebrates.py MODE -- the fusion test of 54 in fishes and birds. Ancestral blocks = chromosomes of one reference species (fishes: the 24-chromosome species with most genes; birds: chicken).
MODE design: prints only the number of fused chromosomes and the standard error each group would have (no estimate). MODE open: the test."""
import sys, importlib, numpy as np, pandas as pd, pairwise as P, warnings; warnings.filterwarnings("ignore"); S = P.S; C6 = S.C6; mode = sys.argv[1]; rng = np.random.default_rng(0); ALL = []
def frame(a, b, ref):
    ix = a.index.intersection(b.index); a = a.loc[ix].copy(); b = b.loc[ix].copy()
    for q in (a, b):
        q["anc"] = ref.chrom.reindex(q.index).values; e = q.groupby("chrom").mid.agg(["min", "max"]); q["u"] = (q.mid - q.chrom.map(e["min"]).values) / (q.chrom.map(e["max"]) - q.chrom.map(e["min"])).clip(lower=1).values; h = q[q.anc.notna()]; n = h.groupby(["chrom", "anc"]).mid.agg(["min", "max", "size"]); n["share"] = n["size"] / n.groupby("chrom")["size"].transform("sum"); n = n[(n["size"] >= 6) & (n["share"] >= .1)]; k = pd.MultiIndex.from_arrays([q.chrom, q.anc.astype(object)]); m = n.reindex(k); q["w"] = np.clip((q.mid.values - m["min"].values) / np.maximum(m["max"].values - m["min"].values, 1), 0, 1); q["nb"] = q.chrom.map(n.groupby("chrom").size()).values; q["span"] = q.chrom.map(n.reset_index().groupby("chrom").anc.agg(lambda x: "+".join(sorted(map(str, x))))).values; q.sort_values(["chrom", "mid"], inplace=True); q["rk"] = np.arange(len(q))
    B = b.reindex(a.index); i = np.arange(len(a) - 1); v = lambda q, c: q[c].values; ok = (v(a, "chrom")[i] == v(a, "chrom")[i + 1]) & (v(B, "chrom")[i] == v(B, "chrom")[i + 1]) & (np.abs(v(B, "rk")[i] - v(B, "rk")[i + 1]) == 1) & (v(a, "anc")[i] == v(a, "anc")[i + 1]); i = i[ok]; f = lambda q, c: (lambda x: np.minimum(x, 1 - x))((v(q, c)[i].astype(float) + v(q, c)[i + 1].astype(float)) / 2); la = np.maximum(v(a, "mid")[i + 1] - v(a, "mid")[i], 1.); lb = np.maximum(np.abs(v(B, "mid")[i + 1] - v(B, "mid")[i]), 1.)
    g = pd.DataFrame(dict(c=v(a, "chrom")[i], d=v(B, "chrom")[i], m=v(a, "anc")[i], na=v(a, "nb")[i], sa=v(a, "span")[i], sb=v(B, "span")[i], z=np.log(lb / la), u=(f(a, "u") + f(B, "u")) / 2, w=(f(a, "w") + f(B, "w")) / 2, ll=(np.log(la) + np.log(lb)) / 2)); g = g[(la >= 1000) & (lb >= 1000) & np.isfinite(g.w) & (g.sa == g.sb)]; return g
for g in ("fishes", "birds"):
    tr = S.TREES[g](); p = pd.concat([C6.load(x)[1] for x in (g, g + "_new")]).drop_duplicates(["species", "gene"]) if mode != "x" else None; ps = {s: x.drop_duplicates("gene").set_index("gene")[["chrom", "mid"]] for s, x in p.groupby("species")}; nc = {s: (x.groupby("chrom").size() >= 5).sum() for s, x in ps.items()}
    ref = "Gallus_gallus" if g == "birds" else max((s for s in ps if nc[s] == 24), key=lambda s: (len(ps[s]), s)); R0 = ps[ref]; R0 = R0[R0.groupby("chrom").mid.transform("size") >= 5]; pairs = S.disjoint_pairs(tr, sorted(ps)); fused, free = [], []
    for k, (a, b, t) in enumerate(pairs):
        if len(ps[a].index.intersection(ps[b].index)) < 40: continue
        F = frame(ps[a], ps[b], R0)
        for c, h in F.groupby("c"):
            h = h[h.d == h.d.mode()[0]]
            if len(h) < 8: continue
            h = h.assign(z=h.z.clip(*np.percentile(h.z, [5, 95])))
            if h.na.iloc[0] == 1: e = 1 - 2 * h.u.values; M = np.c_[np.ones(len(h)), h.ll - h.ll.mean(), e - e.mean()]; free.append((k, c, np.linalg.lstsq(M, h.z.values, rcond=None)[0][2]))
            elif h.na.iloc[0] >= 2:
                h = h[h.groupby("m").z.transform("size") >= 4]
                if h.m.nunique() < 2 or len(h) < 10: continue
                D = [(h[v] - h.groupby("m")[v].transform("mean")).values for v in ("z", "ll", "u", "w")]; M = np.c_[D[1], -2 * D[2], -2 * D[3]]; s, rs = np.linalg.lstsq(M, D[0], rcond=None)[:2]; df = len(h) - h.m.nunique() - 3
                if df < 3: continue
                sig = np.sum((D[0] - M @ s) ** 2) / df; cv = np.linalg.inv(M.T @ M); fused.append((g, k, h.sa.iloc[0], len(h), s[1], s[2], cv[1, 1], cv[2, 2], sig))
    U = pd.DataFrame(free, columns=["pair", "c", "s"]); R = U.groupby("pair").s.agg(["mean", "size", "var"]); R = R[R["size"] >= 5]; se2 = R["var"] / R["size"]; tau2 = max(np.var(R["mean"]) - se2.mean(), 1e-9); R["shift"] = R["mean"] * tau2 / (tau2 + se2); F = pd.DataFrame(fused, columns="group pair blocks n cur anc vcur vanc sig".split()); F = F[F.pair.isin(R.index)]; F["s"] = F.pair.map(R["shift"]); ALL.append(F); print(g, "reference", ref, "species pairs", len(R), "unfused units", len(U), "fused units", len(F), "distinct", F.blocks.nunique(), "| reliability of the shift %.2f" % (tau2 / (tau2 + se2.mean())), "| expected standard error, current %.2f ancestral %.2f" % tuple(1 / np.sqrt(np.sum(F.s ** 2 / F[v] / F.sig)) for v in ("vcur", "vanc")), flush=True)
F = pd.concat(ALL); print("pooled expected standard error, current %.2f ancestral %.2f" % tuple(1 / np.sqrt(np.sum(F.s ** 2 / F[v] / F.sig)) for v in ("vcur", "vanc")), "n", len(F))
if mode == "open":
    out = []; F["sig"] = np.maximum(F.sig, F.sig.quantile(.1))
    for lab, H in [("pooled", F)] + list(F.groupby("group")):
        for v in ("cur", "anc"):
            w = 1 / H["v" + v] / H.sig; est = lambda i: np.sum((w * H.s * H[v]).values[i]) / np.sum((w * H.s ** 2).values[i]); n = len(H); o = est(np.arange(n)); key = (H.group + H.pair.astype(str)).values; uq = np.unique(key); ids = [np.flatnonzero(key == q) for q in uq]; bs = [est(np.concatenate([ids[i] for i in rng.integers(0, len(ids), len(ids))])) for _ in range(2000)]; t = (w * H.s * H[v]).values; nul = (rng.choice([-1, 1], (10000, n)) @ t); pv = (1 + (nul >= t.sum()).sum()) / 10001; out.append(dict(group=lab, position=v, response=o, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p=pv, fused=n, pairs=len(uq))); print(out[-1])
    pd.DataFrame(out).to_csv("tables/fused_vertebrates.csv", index=False)
