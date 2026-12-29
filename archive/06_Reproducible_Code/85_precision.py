"""85_precision.py -- EXPLORATORY repair. The slope of a chromosome whose regions all lie near one place is an extrapolation and can be huge. Here each chromosome's shift is divided by sqrt(its sampling variance + the pair's robust spread), so badly measured chromosomes count little. The sign-flip test is the same (50_shift.test). Shifts are also reported in natural units: precision-weighted, in log length between centre (0) and end (1).
Three ways of removing region length are compared: straight line (as before), flexible curve (5 length classes), and length TIMES growth left free by using ranks within length class."""
import importlib, numpy as np, pandas as pd, pairwise as P, vert, json, warnings; warnings.filterwarnings("ignore"); S = P.S; G = S.G; C6 = S.C6; T81 = importlib.import_module("81_gene_bodies")
def slopes(F, mn=8, how="line", minspread=.1):
    out = []
    for (k, c), h in F.groupby(["pair", "c"]):
        if len(h) < mn: continue
        z = h.z.clip(*np.percentile(h.z, [5, 95])).values; x = 1 - 2 * h.u.values; l = h.ll.values
        if np.std(x) < minspread: continue
        if how == "line": L = (l - l.mean())[:, None]
        else:
            q = pd.qcut(l, min(5, max(2, len(h) // 5)), labels=False, duplicates="drop"); L = np.eye(int(np.nanmax(q)) + 1)[q][:, 1:]
            if how == "curve+line": L = np.c_[L, l - l.mean()]
        M = np.c_[np.ones(len(h)), L, x - x.mean()]; df = len(h) - M.shape[1]
        if df < 4: continue
        b, *_ = np.linalg.lstsq(M, z, rcond=None); e = z - M @ b; XtX = np.linalg.pinv(M.T @ M); v = np.sum(e ** 2) / df * XtX[-1, -1]; out.append((k, c, len(h), b[-1], v))
    return pd.DataFrame(out, columns="pair chrom n pos v".split())
def standard(B):
    B = B[B.groupby("pair").pos.transform("size") >= 4].copy(); floor = B.groupby("pair").v.transform("median") * .1; t2 = B.groupby("pair").pos.transform(lambda x: (1.4826 * np.median(np.abs(x))) ** 2); B["d"] = B.pos / np.sqrt(np.maximum(B.v, floor) + t2); return B
def shared(B):
    """precision-weighted mean product of shifts of different chromosomes, per pair"""
    out = {}
    for k, h in B.groupby("pair"):
        w = 1 / (h.v + np.median(h.v) * .1 + (1.4826 * np.median(np.abs(h.pos))) ** 2).values; x = h.pos.values; a = (w[:, None] * w[None]); np.fill_diagonal(a, 0); out[k] = np.sum(a * np.outer(x, x)) / a.sum()
    return pd.Series(out)
def group_frames():
    """region frames of every group, from raw positions and the pairwise rule"""
    sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); lin = {int(t): str(l).split(";") for t, l in zip(sc.taxid, sc.lineage)}; sp2 = {str(v).replace(" ", "_"): int(k) for k, v in zip(sc.taxid, sc.species)}; out = {}
    for g in ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"]: p = C6.load(g)[1]; out[g] = P.frames(p, S.disjoint_pairs(S.TREES[g.replace("_new", "")](), sorted(p.species.unique())))
    tab = lambda f: {t: d.rename(columns={"acc": "chrom"})[["chrom", "mid"]] for t, d in vert.load_genes(f).items() if t in lin}
    for g, f in (("squamates", G.R0 + "/data/genes/squamates.genes.tsv.gz"), ("amphibians", G.R0 + "/data/genes/amphibians.genes.tsv.gz"), ("plants", "inputs/genes_new/plants_all.tsv.gz")): q = tab(f); L = {t: lin[t] for t in (q if g != "plants" else sc[(sc.kingdom == "Viridiplantae") & sc.assembly.str.startswith("GCF")].taxid.astype(int))}; pr = P.taxonomy_pairs(L); out[g] = P.frames(pd.concat([d.reset_index().rename(columns={"sym": "gene"}).assign(species=t) for t, d in q.items()]), [(a, b, np.nan) for a, b, _ in pr])
    ins = []
    for k, o in enumerate(("coleoptera", "diptera", "hymenoptera")): p = pd.read_pickle(f"inputs/{o}_positions.pkl"); key = {x: sp2.get(str(x).replace(" ", "_")) for x in p.species.unique()}; pr = P.taxonomy_pairs({x: lin[v] for x, v in key.items() if v in lin}); F = P.frames(p, [(a, b, np.nan) for a, b, _ in pr]); ins.append(F.assign(pair=F.pair + 1000 * k))
    out["insects"] = pd.concat(ins); return out
if __name__ == "__main__":
    rows = []; FR = group_frames(); pd.to_pickle(FR, "inputs/frames_all.pkl")
    for g, F in FR.items():
        r = dict(group=g); txt = []
        for how in ("line", "curve", "curve+line"):
            B = standard(slopes(F, how=how)); q = S.test(B[["pair", "chrom", "d"]], B=4000); r.update({"pairs": q["pairs"], how: q["coordination"], how + "_lo": q["lo"], how + "_hi": q["hi"], how + "_p": q["p"]}); txt.append(f"{how} {q['coordination']:.3f} ({q['lo']:.3f},{q['hi']:.3f}) p{q['p']:.4f}")
            if how == "line": C = shared(B); C = C.clip(*np.percentile(C, [2, 98])); sd = np.sqrt(max(C.mean(), 0)); r["shared_sd"] = sd; B.to_csv(f"tables/precise_{g}.csv", index=False)
        rows.append(r); print(f"{g:12s} pairs {r['pairs']} |", " | ".join(txt), f"| shared shift SD {sd:.3f}", flush=True)
    pd.DataFrame(rows).to_csv("tables/precision.csv", index=False)
