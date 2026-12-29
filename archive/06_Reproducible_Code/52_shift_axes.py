"""52_shift_axes.py -- EXPLORATORY. Two questions about 50/51.
(1) Length or position? On each chromosome of each species pair: z = a + b_len*(centred log length) + b_pos*(end-ness); a, b_len, b_pos are estimated per chromosome, so nothing is shared across chromosomes. Coordination of each slope is tested by sign flips.
    End-ness = -|relative position from the centre| scaled 0 (centre) to 1 (end); the same with log10(distance to the end in bp) instead.
(2) Assembly error? Does the genome-wide mean of b_pos track the difference in assembly contiguity, and does coordination survive after the part explained by it is removed, or with long-read-grade assemblies only (contig N50 >= 1 Mb in both species)?"""
import sys, importlib, regions as G, pandas as pd, numpy as np, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); S = importlib.import_module("50_shift"); C1 = importlib.import_module("51_shift_controls") if False else None; C6 = S.C6
sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False); sc["sp"] = sc.species.str.split().str[:2].str.join("_"); sc = sc.sort_values("contig_n50", ascending=False).drop_duplicates("sp").set_index("sp"); n50 = np.log10(sc.contig_n50.astype(float))
def frame(W, pos, L, K, pr):
    ix = {s: i for i, s in enumerate(W.index)}; lw = np.log(W.values); out = []
    for k, (a, b, t) in enumerate(pr):
        i, j = ix[a], ix[b]; g = pd.DataFrame(dict(pair=k, c=K[i].astype(object), d=K[j].astype(object), z=lw[j] - lw[i], u=((pos[i] + pos[j]) / 2).astype(float), bp=((np.log10(np.maximum(pos[i] * L[i], 1e4).astype(float)) + np.log10(np.maximum(pos[j] * L[j], 1e4).astype(float))) / 2), ll=(lw[i] + lw[j]) / 2)); g = g[g.c.notna() & g.d.notna() & np.isfinite(g.z) & np.isfinite(g.u)]; maj = g.groupby("c").d.agg(lambda x: x.mode()[0]); out.append(g[g.d == g.c.map(maj)].assign(time=t))
    return pd.concat(out)
def slopes(F, mn=8):
    out = []
    for (k, c), h in F.groupby(["pair", "c"]):
        if len(h) < mn: continue
        z = h.z.clip(*np.percentile(h.z, [5, 95])).values; l = (h.ll - h.ll.mean()).values; r = dict(pair=k, chrom=c, n=len(h))
        for nm, x in (("pos", 1 - 2 * h.u.values), ("bp", -h.bp.values)):
            X = np.c_[np.ones(len(h)), l, x - x.mean()]; q = np.linalg.lstsq(X, z, rcond=None)[0]; r[nm] = q[2]
            if nm == "pos": r["len"] = q[1]
        r["all"] = np.median(h.z); out.append(r)
    return pd.DataFrame(out)
if __name__ == "__main__":
    rows = []
    for g in sys.argv[1:] or ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"]:
        W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; T = S.TREES[g.replace("_new", "")](); pr = S.disjoint_pairs(T, list(W.index)); pos, L, K = S.layout(W, p); B = slopes(frame(W, pos, L, K, pr)); dq = np.array([n50.get(b, np.nan) - n50.get(a, np.nan) for a, b, _ in pr]); mq = np.array([min(n50.get(a, np.nan), n50.get(b, np.nan)) for a, b, _ in pr]); B.to_csv(f"{G.H}/tables/slopes_{g}.csv", index=False)
        for v in ("len", "pos", "bp"):
            D = B.rename(columns={v: "d"})[["pair", "chrom", "d"]]; r = S.test(D, B=1000); long = D[mq[D.pair.values] >= 6]; rl = S.test(long, B=1000) if long.pair.nunique() >= 5 else None; M = D.groupby("pair").d.mean(); x = dq[M.index.values]; ok = np.isfinite(x); rho = st.spearmanr(x[ok], M[ok]); be = np.polyfit(x[ok], M[ok], 1)[0]; D2 = D[np.isfinite(dq[D.pair.values])].copy(); D2["d"] -= be * dq[D2.pair.values]; ra = S.test(D2, B=1000); gr = st.spearmanr(B.groupby("pair")["all"].median(), M)
            rows.append(dict(group=g, slope=v, **r, long_pairs=rl and rl["pairs"], long=rl and rl["coordination"], long_lo=rl and rl["lo"], long_p=rl and rl["p"], rho_contiguity=rho[0], p_contiguity=rho[1], adj=ra["coordination"], adj_p=ra["p"], rho_growth=gr[0], p_growth=gr[1])); q = rows[-1]
            print(f"{g:12s}{v:4s} {q['coordination']:.3f} ({q['lo']:.3f},{q['hi']:.3f}) p{q['p']:.3f} | N50>=1Mb n{q['long_pairs']} {q['long'] if q['long'] is None else round(q['long'],3)} p{q['long_p'] if q['long_p'] is None else round(q['long_p'],3)} | vs dN50 rho {rho[0]:.2f} p{rho[1]:.3f}; adj {ra['coordination']:.3f} p{ra['p']:.3f} | vs growth rho {gr[0]:.2f} p{gr[1]:.3f}", flush=True)
    pd.DataFrame(rows).to_csv(G.H + "/tables/shift_axes.csv", index=False)
