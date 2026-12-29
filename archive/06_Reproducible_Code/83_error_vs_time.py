"""83_error_vs_time.py -- EXPLORATORY. Assembly error can be shared by all chromosomes of one assembly. But it does not grow with the time since two species split; evolution does.
Per species pair: shared variance C = mean product of the shifts of different chromosomes (shifts clipped at 3 robust SD of the group). Two sources of C: error (constant, the intercept at zero divergence) and evolution (grows with time).
Reported: C in the youngest, middle and oldest third; rank correlation of C with divergence; share of the group's mean C left after subtracting the error floor, where the floor is (i) C in the youngest third, (ii) C between two assemblies of the SAME species (80_two_sources)."""
import importlib, numpy as np, pandas as pd, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); S = importlib.import_module("50_shift"); C6 = S.C6; rows = []; rng = np.random.default_rng(0)
sc = pd.read_csv(S.G.R0 + "/data/species.csv", low_memory=False); sc["sp"] = sc.species.str.split().str[:2].str.join("_"); sc = sc.sort_values("contig_n50", ascending=False).drop_duplicates("sp").set_index("sp")
def shared(B, v="pos", clip=None):
    x = B[v].values; c = clip if clip is not None else 3 * 1.4826 * np.median(np.abs(x)); B = B.assign(q=np.clip(x, -c, c)); g = B.groupby("pair").q.agg(["sum", "size", lambda z: np.sum(z ** 2)]); g.columns = ["s", "n", "q"]; g = g[g.n >= 4]; return ((g.s ** 2 - g.q) / g.n / (g.n - 1)).rename("C"), (g.q / g.n).rename("V"), g.n
Fl = pd.read_csv("tables/two_sources_floor_units.csv")
for g in ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"]:
    W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; pr = S.disjoint_pairs(S.TREES[g.replace("_new", "")](), list(W.index)); B = pd.read_csv(f"tables/slopes_{g}.csv")
    for v in ("pos", "len"):
        clip = 3 * 1.4826 * np.median(np.abs(B[v])); C, V, n = shared(B, v, clip); t = np.array([pr[k][2] for k in C.index]); r = st.spearmanr(t, C); rp = np.array([st.spearmanr(t, rng.permutation(C.values))[0] for _ in range(4000)]); p1 = (1 + np.sum(rp >= r[0])) / 4001; q = np.quantile(t, [1 / 3, 2 / 3]); T = [C[t <= q[0]], C[(t > q[0]) & (t <= q[1])], C[t > q[1]]]; m = [x.mean() for x in T]; se = [x.std() / np.sqrt(len(x)) for x in T]; rv = st.spearmanr(t, V)
        tech = np.nan
        if v == "pos" and g != "lep":
            h = Fl[(Fl.group == g.replace("_new", "")) & Fl["diff"]]; 
            if h.pair.nunique() >= 2: tech = shared(h, "pos", clip)[0].mean()
        rows.append(dict(group=g, shift=v, pairs=len(C), mean_C=C.mean(), young=m[0], middle=m[1], old=m[2], se_young=se[0], se_old=se[2], rho_time=r[0], p_time=p1, rho_total_variance=rv[0], young_share=m[0] / C.mean(), tech_C=tech, tech_share=tech / C.mean(), t_young=q[0])); z = rows[-1]; print(f"{g:12s}{v} C x1000: mean {1e3*z['mean_C']:.2f} | young {1e3*m[0]:.2f}±{1e3*se[0]:.2f} mid {1e3*m[1]:.2f} old {1e3*m[2]:.2f}±{1e3*se[2]:.2f} | rho(C, time) {r[0]:.2f} p {p1:.4f} | total variance vs time {rv[0]:.2f} | same species, two assemblies {1e3*tech:.2f}", flush=True)
    if g == "lep":
        sub = {s: str(sc.submitter.get(s, "")).upper() for s in W.index}; both = [k for k, (a, b, _) in enumerate(pr) if "SANGER" in sub[a] and "SANGER" in sub[b]]; rest = [k for k in range(len(pr)) if k not in both]
        for lab, ks in (("both assembled by the same institute and pipeline", both), ("others", rest)): D = B[B.pair.isin(ks)].rename(columns={"pos": "d"})[["pair", "chrom", "d"]]; u = S.test(D, B=2000) if len(ks) > 5 else {}; print("  lep,", lab, {a: round(x, 3) for a, x in u.items()}); rows.append(dict(group="lep " + lab, shift="pos", pairs=u.get("pairs"), mean_C=u.get("coordination"), p_time=u.get("p")))
d = pd.DataFrame(rows); 
for v in ("pos", "len"): z = d[(d["shift"] == v) & d.rho_time.notna()]; f = np.arctanh(z.rho_time) * np.sqrt(z.pairs - 3); print("all groups combined,", v, "growth of shared variance with time: Stouffer z %.2f p %.2g" % (f.sum() / np.sqrt(len(f)), st.norm.sf(f.sum() / np.sqrt(len(f)))))
d.to_csv("tables/error_vs_time.csv", index=False)
