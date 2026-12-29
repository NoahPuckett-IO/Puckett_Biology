"""51_shift_controls.py -- EXPLORATORY attacks on 50_shift.py: length matching, negative-control labels, assembly quality, divergence time, genome growth."""
import sys, importlib, regions as G, pandas as pd, numpy as np, scipy.stats as st, json, warnings; warnings.filterwarnings("ignore"); S = importlib.import_module("50_shift"); C6 = S.C6; rows = []
sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False); sc["sp"] = sc.species.str.split().str[:2].str.join("_"); qual = sc.groupby("sp").contig_n50.max()
def frame(W, pos, K, pr):
    ix = {s: i for i, s in enumerate(W.index)}; lw = np.log(W.values); out = []
    for k, (a, b, t) in enumerate(pr):
        i, j = ix[a], ix[b]; g = pd.DataFrame(dict(pair=k, c=K[i].astype(object), d=K[j].astype(object), z=lw[j] - lw[i], u=(pos[i] + pos[j]) / 2, ll=(lw[i] + lw[j]) / 2, r=np.arange(len(lw[i])))); g = g[g.c.notna() & g.d.notna() & np.isfinite(g.z)]; maj = g.groupby("c").d.agg(lambda x: x.mode()[0]); out.append(g[g.d == g.c.map(maj)].assign(time=t))
    return pd.concat(out)
def D_of(F, A, B, mn=2): 
    g = F[A | B].assign(A=A[A | B]); m = g.groupby(["pair", "c", "A"]).z.agg(["median", "size"]).unstack("A"); m = m[(m["size"] >= mn).all(axis=1)]; return pd.DataFrame(dict(pair=m.index.get_level_values(0), chrom=m.index.get_level_values(1), d=(m["median"][True] - m["median"][False]).values))
def matched(F, end=.15, mid=.3):
    out = []
    for (k, c), h in F.groupby(["pair", "c"]):
        e, m = h[h.u < end], h[h.u >= mid]
        if len(e) < 2 or len(m) < 2: continue
        j = np.abs(e.ll.values[:, None] - m.ll.values[None]).argmin(1); gap = np.abs(e.ll.values - m.ll.values[j]); ok = gap < .35
        if ok.sum() >= 2: out.append((k, c, np.median(e.z.values[ok] - m.z.values[j][ok])))
    return pd.DataFrame(out, columns="pair chrom d".split())
for g in sys.argv[1:] or ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"]:
    W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; T = S.TREES[g.replace("_new", "")](); pr = S.disjoint_pairs(T, list(W.index)); pos, L, K = S.layout(W, p); F = frame(W, pos, K, pr); F["u"] = F.u.astype(float); u = F.u; rng = np.random.default_rng(0); lab = rng.random(W.shape[1]) < .4; med = F.groupby(["pair", "c"]).ll.transform("median"); q = np.array([min(qual.get(a, np.nan), qual.get(b, np.nan)) for a, b, _ in pr]); hi = set(np.flatnonzero(q >= np.nanmedian(q)))
    T_ = {"ends vs middles": D_of(F, u < .15, u >= .3), "length-matched": matched(F), "ends .00-.10 vs .10-.25": D_of(F, u < .10, (u >= .1) & (u < .25)), "inner middles .25-.375 vs .375-.5": D_of(F, (u >= .25) & (u < .375), u >= .375), "control: random label": D_of(F, pd.Series(lab[F.r.values], F.index), pd.Series(~lab[F.r.values], F.index)), "long vs short regions": D_of(F, F.ll > med, F.ll <= med)}
    T_["best assemblies half"] = T_["ends vs middles"][T_["ends vs middles"].pair.isin(hi)]
    for nm, D in T_.items():
        r = S.test(D, B=1000); rows.append(dict(group=g, test=nm, **r)); print(g, "|", nm, "| %.3f (%.3f to %.3f) p %.3f pairs %d" % (r["coordination"], r["lo"], r["hi"], r["p"], r["pairs"]), flush=True)
    D = T_["ends vs middles"]; a = D.groupby("pair").d.agg(["sum", "size", lambda x: (x ** 2).sum()]); a.columns = ["s", "n", "q"]; a = a[a.n >= 4]; cv = (a.s ** 2 - a.q) / a.n / (a.n - 1); tm = np.array([pr[k][2] for k in a.index]); gr = F.groupby("pair").z.median().reindex(a.index); r1, r2 = st.spearmanr(tm, cv), st.spearmanr(gr, a.s / a.n); half = tm > np.median(tm); rows.append(dict(group=g, test="extra", cov_young=cv[~half].mean(), cov_old=cv[half].mean(), var_young=(a.q / a.n)[~half].mean(), var_old=(a.q / a.n)[half].mean(), rho_time=r1[0], p_time=r1[1], rho_growth=r2[0], p_growth=r2[1])); print(g, "| covariance young %.5f old %.5f; vs time rho %.2f p %.3f | mean shift vs genome growth rho %.2f p %.3f" % (cv[~half].mean(), cv[half].mean(), *r1, *r2), flush=True)
pd.DataFrame(rows).to_csv(G.H + "/tables/shift_controls.csv", index=False)
