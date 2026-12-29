"""71_confirmed_groups_attacks.py -- AFTER opening: influence, length matching and assembly checks in plants, insects and amphibians (exploratory)."""
import importlib, io, contextlib, numpy as np, pandas as pd, scipy.stats as st, pairwise as P, vert, warnings; warnings.filterwarnings("ignore"); S = P.S; G = S.G; X = importlib.import_module("52_shift_axes"); rows = []
src = open("57_other_groups.py").read(); pre = src[:src.index('B["insect orders pooled"]')].replace("return X.slopes(P.frames(p, [(a, b, np.nan) for a, b, _ in pr]))", "return (P.frames(p, [(a, b, np.nan) for a, b, _ in pr]), pr)").replace("ins.append(B[o].assign(pair=B[o].pair + 1000 * k))", "ins.append((B[o][0].assign(pair=B[o][0].pair + 1000 * k), {q + 1000 * k: (key[a], key[b]) for q, (a, b, _) in enumerate(B[o][1])}))")
exec(pre); sets = {"amphibians": (B["amphibians"][0], {q: (a, b) for q, (a, b, _) in enumerate(B["amphibians"][1])}), "insects": (pd.concat([x for x, _ in ins]), {k: v for _, d in ins for k, v in d.items()})}
g = vert.load_genes("inputs/genes_new/plants_all.tsv.gz"); ALL = s[(s.kingdom == "Viridiplantae") & s.assembly.str.startswith("GCF")].taxid.astype(int).tolist(); pr = P.taxonomy_pairs({t: lin[t] for t in ALL}); p = pd.concat([d.rename(columns={"acc": "chrom"})[["chrom", "mid"]].reset_index().rename(columns={"sym": "gene"}).assign(species=t) for t, d in g.items()]); sets["land plants"] = (P.frames(p, [(a, b, np.nan) for a, b, _ in pr]), {q: (a, b) for q, (a, b, _) in enumerate(pr)})
n50 = dict(zip(s.taxid.astype(int), np.log10(s.contig_n50.astype(float))))
def matched(F):
    out = []
    for (k, c), h in F.groupby(["pair", "c"]):
        e, m = h[h.u < .15], h[h.u >= .3]
        if len(e) < 2 or len(m) < 2: continue
        j = np.abs(e.ll.values[:, None] - m.ll.values[None]).argmin(1); ok = np.abs(e.ll.values - m.ll.values[j]) < .35
        if ok.sum() >= 2: out.append((k, c, np.median(e.z.values[ok] - m.z.values[j][ok])))
    return pd.DataFrame(out, columns="pair chrom d".split())
for g_, (F, ids) in sets.items():
    b = X.slopes(F); D = b.rename(columns={"pos": "d"})[["pair", "chrom", "d"]]; n = D.groupby("pair").size(); D = D[D.pair.map(n) >= 4]; full = S.coord(D); loo = [S.coord(D[D.pair != k]) for k in D.pair.unique()]; M = D.groupby("pair").d.mean(); dq = np.array([n50.get(ids[k][1], np.nan) - n50.get(ids[k][0], np.nan) for k in M.index]); ok = np.isfinite(dq); r = st.spearmanr(dq[ok], M[ok]); be = np.polyfit(dq[ok], M[ok], 1)[0]; D2 = D.copy(); D2["d"] -= be * D2.pair.map(dict(zip(M.index, np.where(ok, dq, 0)))); adj = S.test(D2, B=2000); mt = S.test(matched(F), B=2000); gr = st.spearmanr(b.groupby("pair")["all"].median().reindex(M.index), M)
    rows.append(dict(group=g_, coordination=full, loo_min=min(loo), loo_max=max(loo), rho_contiguity=r[0], p_contiguity=r[1], adjusted=adj["coordination"], adjusted_p=adj["p"], length_matched=mt["coordination"], lm_lo=mt["lo"], lm_hi=mt["hi"], lm_p=mt["p"], lm_pairs=mt["pairs"], rho_growth=gr[0], p_growth=gr[1])); print({a: round(v, 3) if isinstance(v, float) else v for a, v in rows[-1].items()}, flush=True)
pd.DataFrame(rows).to_csv("tables/confirmed_groups_attacks.csv", index=False)
