"""97_episodic.py -- EXPLORATORY. Is the shared position shift a steady fraction of regional change, or does it come in rare large episodes?
Per species pair: m = precision-weighted mean shift over chromosomes, Vm = its sampling variance (chromosomes as replicates), s2 = regional variance. Models for the true shared shift S, with m = S + error(Vm):
 steady   S ~ N(0, k s2)                        one parameter. Already allows big and small shifts by chance.
 heavy    S ~ sqrt(k s2) x Student t(nu)        two parameters
 episodic S ~ (1-p) N(0, k0 s2) + p N(0, k1 s2) three parameters
Compared by likelihood, by a parametric bootstrap of the steady model, and by prediction of left-out groups. Data: 11 groups with some 500 regions per pair (frames_all), and, separately, the full Ensembl maps (k = 3)."""
import importlib, numpy as np, pandas as pd, scipy.stats as st, scipy.optimize as so, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); rng = np.random.default_rng(0)
def summarise(F, tag):
    B = M85.standard(M85.slopes(F)); out = []
    for k, h in B.groupby("pair"):
        f = F[F.pair == k]; r = f.z - f.groupby("c").z.transform("median"); s2 = (1.4826 * np.median(np.abs(r))) ** 2; w2 = np.mean(np.clip(r, *np.percentile(r, [5, 95])) ** 2); t2 = (1.4826 * np.median(np.abs(h.pos - h.pos.median()))) ** 2; w = 1 / (h.v + np.median(h.v) * .1 + t2).values; m = np.dot(w, h.pos) / w.sum(); n = len(h); V = np.sum(w ** 2 * (h.pos.values - m) ** 2) / w.sum() ** 2 * n / (n - 1); V = max(V, 1 / w.sum() * .5); out.append(dict(group=tag, pair=k, m=m, V=V, s2=w2, chroms=n, growth=f.z.median(), same=np.mean(np.sign(h.pos) == np.sign(m))))
    return out
gh, gw = np.polynomial.hermite_e.hermegauss(41); gw = gw / gw.sum(); tq = (np.arange(400) + .5) / 400
L = lambda m, v: st.norm.logpdf(m, 0, np.sqrt(v))
def steady(t, d): return L(d.m.values, d.V.values + np.exp(t[0]) * d.s2.values)
def episodic(t, d): p = 1 / (1 + np.exp(-t[0])); return np.logaddexp(np.log(1 - p) + L(d.m.values, d.V.values + np.exp(t[1]) * d.s2.values), np.log(p) + L(d.m.values, d.V.values + np.exp(t[2]) * d.s2.values))
def heavy(t, d): nu = 1 + np.exp(t[1]); lam = nu / st.chi2.ppf(tq, nu); return np.logaddexp.reduce(L(d.m.values[:, None], d.V.values[:, None] + np.exp(t[0]) * d.s2.values[:, None] * lam[None]), axis=1) - np.log(len(tq))
def fit(f, d, starts): return min((so.minimize(lambda t: -f(t, d).sum(), s, method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-4, fatol=1e-5)) for s in starts), key=lambda r: r.fun)
MOD = dict(steady=(steady, [[-2.], [-5.]]), heavy=(heavy, [[-3., 0.], [-5., -1.]]), episodic=(episodic, [[-1., -6., 0.], [-2., -4., 1.], [0., -5., -1.]]))
def run(D, lab, B=200):
    r = {k: fit(f, D, s) for k, (f, s) in MOD.items()}; g = D.group.unique(); cv = {k: 0. for k in MOD}
    folds = [D.group == x for x in g] if len(g) > 3 else [np.arange(len(D)) % 8 == i for i in range(8)]
    for h in folds:
        for k, (f, s) in MOD.items(): cv[k] += f(fit(f, D[~h], s).x, D[h]).sum()
    obs = {k: 2 * (r["steady"].fun - r[k].fun) for k in ("heavy", "episodic")}; k = np.exp(r["steady"].x[0]); nul = []
    for b in range(B): e = D.assign(m=rng.normal(0, np.sqrt(D.V + k * D.s2))); a = fit(steady, e, [[np.log(k)]]).fun; nul.append([2 * (a - fit(heavy, e, [[np.log(k), 2.]]).fun), 2 * (a - fit(episodic, e, [[-1., np.log(k) - 2, np.log(k) + 1]]).fun)])
    nul = np.array(nul); t = r["episodic"].x; p, k0, k1 = 1 / (1 + np.exp(-t[0])), np.exp(t[1]), np.exp(t[2])
    if k0 > k1: p, k0, k1 = 1 - p, k1, k0
    a = np.log(p) + L(D.m.values, D.V.values + k1 * D.s2.values); b_ = np.log(1 - p) + L(D.m.values, D.V.values + k0 * D.s2.values); post = 1 / (1 + np.exp(b_ - a)); out = dict(data=lab, pairs=len(D), k_steady=k, p_episode=p, k_quiet=k0, k_episode=k1, nu=1 + np.exp(r["heavy"].x[1]), LR_heavy=obs["heavy"], LR_episodic=obs["episodic"], P_heavy=(1 + np.sum(nul[:, 0] >= obs["heavy"])) / (B + 1), P_episodic=(1 + np.sum(nul[:, 1] >= obs["episodic"])) / (B + 1), cv_gain_heavy=cv["heavy"] - cv["steady"], cv_gain_episodic=cv["episodic"] - cv["steady"]); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in out.items()}, flush=True); return out, post
if __name__ == "__main__":
    FR = pd.read_pickle("inputs/frames_all.pkl"); D = pd.DataFrame([x for g, F in FR.items() for x in summarise(F, g)]); D = D[D.s2 > 0].reset_index(drop=True); o1, D["post"] = run(D, "11 groups"); T80 = importlib.import_module("80_two_sources"); P = M85.P; q = pd.read_csv("tables/spatial_scale_pairs.csv").drop_duplicates("pair"); r2 = np.random.default_rng(1); out = []
    for r in q.itertuples():
        a, b = T80.ens(r.a + "_gene_ensembl"), T80.ens(r.b + "_gene_ensembl"); ix = a.index.intersection(b.index); j = ix[r2.random(len(ix)) < 1 / 3]; f = P.pair_frame(a.loc[j, ["chrom", "mid"]], b.loc[j, ["chrom", "mid"]], r.pair)
        if f is not None and len(M85.slopes(f)) >= 4: out += [dict(x, a=r.a, b=r.b, kind=r.kind) for x in summarise(f, r.group)]
    Z = pd.DataFrame(out); N = Z[Z.kind == "between species"].reset_index(drop=True); o2, N["post"] = run(N, "full Ensembl maps"); pd.DataFrame([o1, o2]).to_csv("tables/episodic.csv", index=False); D.to_csv("tables/episodic_pairs.csv", index=False); pd.concat([N, Z[Z.kind != "between species"]]).to_csv("tables/episodic_pairs_ensembl.csv", index=False)
    print(D.assign(big=D.post > .8).groupby("group").agg(pairs=("m", "size"), episodes=("big", "sum")).T.to_string()); print(N.sort_values("post", ascending=False).head(14)[["a", "b", "group", "m", "growth", "s2", "same", "post"]].round(3).to_string())
    for lab, h in (("11 groups", D), ("Ensembl", N)): e = h[h.post > .8]; print(lab, "episodes", len(e), "of", len(h), "| share of summed m^2 in the top tenth of pairs %.2f" % (np.sort(h.m ** 2)[-len(h) // 10:].sum() / np.sum(h.m ** 2)), "| ends gain in the growing genome: %d of %d" % (np.sum(e.m * e.growth > 0), len(e)))
