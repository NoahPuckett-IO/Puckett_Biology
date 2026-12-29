"""94_gc_test.py MODE -- runs FROZEN_PLAN_GC.md. MODE design: counts only. MODE open: the tests."""
import sys, os, importlib, numpy as np, pandas as pd, pairwise as P, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); T80 = importlib.import_module("80_two_sources"); S = P.S; mode = sys.argv[1]
def table(k):
    raw = pd.read_csv(f"inputs/ensembl/{k}_gene_ensembl.tsv", sep="\t", dtype=str); raw.columns = ["id", "gene", "chrom", "start", "end"]; raw["gene"] = raw.gene.str.upper(); g = pd.read_csv(f"inputs/ensembl_gc/{k}.tsv", sep="\t", dtype=str); g.columns = ["id", "gc"]; e = T80.ens(k + "_gene_ensembl"); m = raw.dropna(subset=["gene"]).drop_duplicates("gene").merge(g.drop_duplicates("id"), on="id").set_index("gene").gc.astype(float) / 100; e["gc"] = m.reindex(e.index); return e[(e.gc > .05) & (e.gc < .95)]
def gc_slopes(a, b, k):
    """slope of the change in logit GC on closeness to the end, chromosome by chromosome (main partner only)"""
    ix = a.index.intersection(b.index); a, b = a.loc[ix], b.loc[ix]; U = []
    for q in (a, b): e = q.groupby("chrom").mid.agg(["min", "max"]); u = (q.mid - q.chrom.map(e["min"])) / (q.chrom.map(e["max"]) - q.chrom.map(e["min"])).clip(lower=1); U.append(np.minimum(u, 1 - u).values)
    lg = lambda p: np.log(p / (1 - p)); f = pd.DataFrame(dict(c=a.chrom.values, d=b.chrom.values, z=lg(b.gc.values) - lg(a.gc.values), x=1 - (U[0] + U[1]), dl=np.log(b.glen.values) - np.log(a.glen.values), ml=(np.log(b.glen.values) + np.log(a.glen.values)) / 2)); f = f[f.d == f.c.map(f.groupby("c").d.agg(lambda x: x.mode()[0]))]; out = []
    for c, h in f.groupby("c"):
        if len(h) < 12 or h.x.std() < .1: continue
        z = h.z.clip(*np.percentile(h.z, [5, 95])).values; M = np.c_[np.ones(len(h)), h.dl - h.dl.mean(), h.ml - h.ml.mean(), h.x - h.x.mean()]; r, *_ = np.linalg.lstsq(M, z, rcond=None); e = z - M @ r; v = np.sum(e ** 2) / (len(h) - 4) * np.linalg.pinv(M.T @ M)[-1, -1]; out.append((k, c, len(h), r[-1], v))
    return pd.DataFrame(out, columns="pair chrom n pos v".split())
q = pd.read_csv("tables/spatial_scale_pairs.csv").drop_duplicates("pair"); rng = np.random.default_rng(0); L, GCs, SZ, lost = {}, {}, {}, []
for r in q.itertuples():
    if not all(os.path.exists(f"inputs/ensembl_gc/{s}.tsv") for s in (r.a, r.b)): lost.append((r.a, r.b)); continue
    a, b = table(r.a), table(r.b); ix = a.index.intersection(b.index); j = ix[rng.random(len(ix)) < 1 / 3]; f = P.pair_frame(a.loc[j, ["chrom", "mid"]], b.loc[j, ["chrom", "mid"]], r.pair)
    if f is None: lost.append((r.a, r.b)); continue
    s = M85.slopes(f); g = gc_slopes(a, b, r.pair)
    if len(s) < 4 or len(g) < 4: lost.append((r.a, r.b)); continue
    s, g = M85.standard(s), M85.standard(g); w = s.set_index("chrom").d.to_frame("size").join(g.set_index("chrom").d.rename("gc"), how="inner")
    if len(w) < 4: lost.append((r.a, r.b)); continue
    GCs.setdefault(r.kind, []).append(g); SZ.setdefault(r.kind, []).append(s); L.setdefault(r.kind, []).append((r.group, r.a, r.b, w.gc.values, w["size"].values))
print("pairs", {k: len(v) for k, v in L.items()}, "units", {k: sum(len(x[3]) for x in v) for k, v in L.items()}, "lost", lost)
if mode == "open":
    rows = []
    def rep(lab, r): rows.append(dict(test=lab, **r)); print(lab, {a: round(b, 4) if isinstance(b, float) else b for a, b in r.items()}, flush=True)
    col = ["pair", "chrom", "d"]; bs = "between species"; rep("G1 GC shifts coincide, between species", S.test(pd.concat(GCs[bs])[col], B=10000, seed=1))
    neg = T80.ctest([(-x, y) for _, _, _, x, y in L[bs]], B=10000, seed=1); neg.update(coordination=-neg["coordination"], lo=-neg["hi"], hi=-neg["lo"]); rep("G2 GC shift x size shift on OTHER chromosomes (p for negative)", neg); rep("   the same, p for positive", T80.ctest([(x, y) for _, _, _, x, y in L[bs]], B=10000, seed=1))
    rep("G3 GC shifts, same species", S.test(pd.concat(GCs["same species"])[col], B=10000, seed=1)); rep("secondary: size shifts, same pairs", S.test(pd.concat(SZ[bs])[col], B=10000, seed=1))
    for g in ("fishes", "mammals"): z = [(x, y) for gg, _, _, x, y in L[bs] if gg == g]; rep(f"secondary: G2 in {g} (p for positive)", T80.ctest(z, B=10000, seed=1)) if len(z) > 3 else None
    same = [np.corrcoef(x, y)[0, 1] for _, _, _, x, y in L[bs]]; print("secondary: correlation of GC and size shift on the SAME chromosome, median over pairs %.3f, positive in %d of %d" % (np.median(same), np.sum(np.array(same) > 0), len(same))); pd.DataFrame(rows).to_csv("tables/gc_test.csv", index=False); pd.DataFrame([dict(group=g, a=a, b=b, gc=np.mean(x), size=np.mean(y), n=len(x)) for g, a, b, x, y in L[bs]]).to_csv("tables/gc_pairs.csv", index=False)
