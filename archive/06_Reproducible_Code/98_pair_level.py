"""98_pair_level.py -- CORRECTION. Cross-quantity tests (shift of X on one chromosome against shift of Y on others) with the species pair as the unit.
Flipping the signs of chromosomes tests whether X and Y shifts are chromosome-level noise. When X and Y are each shared inside a pair, that null is too narrow for the question 'do X and Y move together across lineages?'. Here the sign of Y is flipped for whole pairs (two-sided, 20,000 flips), and pair means are also compared by rank correlation."""
import importlib, numpy as np, pandas as pd, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); T80 = importlib.import_module("80_two_sources"); rng = np.random.default_rng(0); rows = []
def plev(lab, L, n=20000):
    o, per = T80.cross(L); v, N = per[:, 0], per[:, 1].sum(); z = (rng.choice([-1, 1], (n, len(v))) @ v) / N; i = rng.integers(0, len(v), (4000, len(v))); bs = per[i, 0].sum(1) / per[i, 1].sum(1); mx, my = np.array([np.mean(x) for x, _ in L]), np.array([np.mean(y) for _, y in L]); s = np.sign(mx); r = st.spearmanr(np.r_[mx, -mx], np.r_[my, -my])[0]; nr = [(lambda f: st.spearmanr(np.r_[mx, -mx], np.r_[my * f, -my * f])[0])(rng.choice([-1, 1], len(mx))) for _ in range(2000)]; rows.append(dict(test=lab, pairs=len(L), cross=o, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5), p_pairs=(1 + np.sum(np.abs(z) >= abs(o))) / (n + 1), rho=r, p_rho=(1 + np.sum(np.abs(nr) >= abs(r))) / 2001, p_chromosomes=T80.ctest(L, B=2000)["p"])); print({a: (round(float(b), 4) if not isinstance(b, str) else b) for a, b in rows[-1].items()}, flush=True)
def join(a, b): a, b = M85.standard(M85.slopes(a)), M85.standard(M85.slopes(b)); j = a.set_index(["pair", "chrom"]).d.to_frame("x").join(b.set_index(["pair", "chrom"]).d.rename("y"), how="inner"); return [(h.x.values, h.y.values) for _, h in j.groupby(level=0) if len(h) >= 4]
if __name__ == "__main__":
    import os, sys, io, contextlib; sys.argv = ["94_gc_test.py", "design"]; ns = {}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(open("94_gc_test.py").read(), "94", "exec"), ns)
    Q = ns["L"]["between species"]; plev("GC shift x size shift, all", [(x, y) for *_, x, y in Q])
    for g in ("fishes", "mammals"): plev("GC shift x size shift, " + g, [(x, y) for gg, _, _, x, y in Q if gg == g])
    T81 = importlib.import_module("81_gene_bodies"); S = M85.S; P = T81.P; GB = {}
    for g, (fs, tree) in T81.SETS.items():
        D = {t: d for t, d in T81.load(fs).items() if t in T81.lin}
        if tree: T = S.TREES[tree](); by = {T81.nm[t]: t for t in D}; pr = [(by[a], by[b]) for a, b, _ in S.disjoint_pairs(T, sorted(by))]
        else: pr = [(a, b) for a, b, _ in P.taxonomy_pairs({t: T81.lin[t] for t in D})]
        x = [T81.frames(D[a], D[b], k) for k, (a, b) in enumerate(pr)]; x = [i for i in x if i[0] is not None]; GB[g] = (pd.concat([i[0] for i in x]), pd.concat([i[1] for i in x]))
    if True:
        allL = []
        for g, (a, b) in GB.items():
            L = join(a, b); allL += L if g in ("fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new", "squamates", "amphibians") else []
            if len(L) >= 5: plev("gene lengths x gaps, " + g, L)
        plev("gene lengths x gaps, all vertebrates", allL)
    pd.DataFrame(rows).to_csv("tables/pair_level.csv", index=False)
