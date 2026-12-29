"""54_fused_ends.py -- EXPLORATORY natural experiment in Lepidoptera (no localised centromeres). When two ancestral chromosomes (Merian elements) fuse, two former ends become interior. In sister pairs that BOTH carry the fused chromosome, do regions follow the genome-wide end-versus-middle shift of that species pair (measured on unfused chromosomes only) by their CURRENT position or by their ANCESTRAL position?
Per fused chromosome: regress change on log length, current end-ness and ancestral end-ness together, one intercept per Merian block; multiply slopes by the pair's shift s measured elsewhere. Sign flips of whole fused chromosomes give p; bootstrap over pairs gives intervals. Scale: 1 = the same response as an unfused chromosome."""
import importlib, regions as G, pandas as pd, numpy as np, warnings; warnings.filterwarnings("ignore"); S = importlib.import_module("50_shift"); X = importlib.import_module("52_shift_axes"); C6 = S.C6
mer = pd.read_csv("inputs/merian_odb10.tsv", sep="\t", header=None).set_index(0)[2]; W, p, ch = C6.load("lep"); W = W[W.notna().mean(axis=1) > .5]; T = S.TREES["lep"](); pr = S.disjoint_pairs(T, list(W.index)); pos, L, K = S.layout(W, p); lw = np.log(W.values); ix = {s: i for i, s in enumerate(W.index)}; ga = [c.split("|")[0] for c in W.columns]; m = np.array([mer.get(g, "") for g in ga], dtype=object); q = p[p.species.isin(W.index)].copy(); q["m"] = q.gene.map(mer); q = q.dropna(subset=["m"]); n = q.groupby(["species", "chrom", "m"]).mid.agg(["min", "max", "size"]); n = n[n["size"] >= 15]
anc = {}                                                                # position inside the Merian block, from this species' own genes
for (s, c, mm), r in n.iterrows(): anc.setdefault((s, c), {})[mm] = (r["min"], r["max"])
mid = p[p.species.isin(W.index)].pivot_table(index="species", columns="gene", values="mid", aggfunc="first").reindex(W.index); MID = (mid.reindex(columns=ga).values + mid.reindex(columns=[c.split("|")[1] for c in W.columns]).values) / 2
def ancestral(i, sp):
    out = np.full(len(ga), np.nan); 
    for j in range(len(ga)):
        d = anc.get((sp, K[i][j]));
        if d and m[j] in d and np.isfinite(MID[i, j]): lo, hi = d[m[j]]; u = np.clip((MID[i, j] - lo) / (hi - lo), 0, 1); out[j] = min(u, 1 - u)
    return out
fused, free = [], []
for k, (a, b, t) in enumerate(pr):
    i, j = ix[a], ix[b]; A = ancestral(i, a); B_ = ancestral(j, b); g = pd.DataFrame(dict(c=K[i].astype(object), d=K[j].astype(object), z=lw[j] - lw[i], u=((pos[i] + pos[j]) / 2).astype(float), w=(A + B_) / 2, m=m, ll=(lw[i] + lw[j]) / 2)); g = g[g.c.notna() & g.d.notna() & np.isfinite(g.z) & np.isfinite(g.w)]
    for c, h in g.groupby("c"):
        h = h[h.d == h.d.mode()[0]]; na, nb = anc.get((a, c), {}), anc.get((b, h.d.iloc[0]), {})
        if len(h) < 12: continue
        if set(na) != set(nb): continue                                 # a fusion in only one of the two: skip
        z = h.z.clip(*np.percentile(h.z, [5, 95])).values; h = h.assign(z=z); h = h[h.groupby("m").z.transform("size") >= 6]
        if len(na) == 1:
            e = 1 - 2 * h.u.values; M = np.c_[np.ones(len(h)), h.ll - h.ll.mean(), e - e.mean()]
            if len(h) >= 12: free.append((k, c, np.linalg.lstsq(M, h.z.values, rcond=None)[0][2]))
        elif h.m.nunique() >= 2:
            D = [(h[v] - h.groupby("m")[v].transform("mean")).values for v in ("z", "ll", "u", "w")]; M = np.c_[D[1], -2 * D[2], -2 * D[3]]; s = np.linalg.lstsq(M, D[0], rcond=None)[0]; cv = np.linalg.inv(M.T @ M); fused.append((k, c, "+".join(sorted(na)), len(h), s[1], s[2], cv[1, 1], cv[2, 2], np.corrcoef(M[:, 1], M[:, 2])[0, 1]))
R = pd.DataFrame(free, columns=["pair", "chrom", "s"]).groupby("pair").s.agg(["mean", "size", "var"]); R = R[R["size"] >= 8]; R["se2"] = R["var"] / R["size"]; tau2 = max(np.var(R["mean"]) - R.se2.mean(), 1e-9); R["shift"] = R["mean"] * tau2 / (tau2 + R.se2)      # shrunken shift
F = pd.DataFrame(fused, columns="pair chrom merians n cur anc vcur vanc collinearity".split()); F = F[F.pair.isin(R.index)]; F["s"] = F.pair.map(R["shift"]); F.to_csv("tables/fused_ends.csv", index=False); rng = np.random.default_rng(0); print("fused chromosomes", len(F), "pairs", F.pair.nunique(), "distinct fusions", F.merians.nunique(), "| median collinearity of the two positions %.2f" % F.collinearity.median())
U = pd.DataFrame(free, columns=["pair", "chrom", "s"]); U = U[U.pair.isin(R.index)]; a = U.groupby("pair").s.agg(["sum", "size"]); o_ = (U.pair.map(a["sum"]) - U.s) / (U.pair.map(a["size"]) - 1); k_ = U.pair.map(tau2 / (tau2 + R["var"] / (R["size"] - 1))); U["other"] = o_ * k_; unit = np.sum(U.other * U.s) / np.sum(U.other ** 2); print("calibration: response of unfused chromosomes to the shift of the others %.2f (n %d)" % (unit, len(U)))
out = []; anc_f = "M17+M20"; print(F.merians.value_counts().head(6).to_dict())
for lab, H_ in (("all", F), ("M17+M20 (old, shared by most moths and butterflies)", F[F.merians == anc_f]), ("all other fusions", F[F.merians != anc_f])):
    for v in ("cur", "anc"):
        est = lambda h: np.sum(h.s * h[v] / h["v" + v]) / np.sum(h.s ** 2 / h["v" + v]); o = est(H_); G_ = [h for _, h in H_.groupby("pair")]; bs = [est(pd.concat([G_[i] for i in rng.integers(0, len(G_), len(G_))])) for _ in range(1000)]; nul = np.array([np.sum(H_.s * H_[v] * rng.choice([-1, 1], len(H_)) / H_["v" + v]) / np.sum(H_.s ** 2 / H_["v" + v]) for _ in range(4000)]); pv = (1 + (nul >= o).sum()) / 4001; out.append(dict(fusions=lab, position=v, response=o, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p=pv, fused=len(H_), pairs=H_.pair.nunique(), unfused_response=unit)); print(lab, "|", v, "response %.2f (%.2f to %.2f) p %.4f n %d" % (o, *np.percentile(bs, [2.5, 97.5]), pv, len(H_)))
pd.DataFrame(out).to_csv("tables/fused_ends_summary.csv", index=False)
