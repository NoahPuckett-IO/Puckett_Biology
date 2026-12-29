"""137_two_dials.py synthetic|open -- frozen test of one quantitative theory of the placement index: TWO DIALS ON ONE LANDSCAPE. See FROZEN_PLAN_ALIGNMENTS_THEORY.md.
Every species loses DNA at L*lambda(x) and gains it at G*gamma(x); lambda and gamma are the same for all species, only the dials L and G differ and are inherited. Then the net shift between sisters is a*(G_X-G_Y) - b*(L_X-L_Y) with the SAME a and b for every pair, although a and b never enter genome size if gain balances loss."""
import importlib, sys, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); N2 = importlib.import_module("132_nets_test")
def prep(D):
    D = D.copy(); n = D["cov"] * 1e6
    for c in ("lossX", "lossY", "gainX", "gainY"): D["r" + c] = D[c] / n
    D["dL"], D["dG"] = D.rlossX - D.rlossY, D.rgainX - D.rgainY; return D
def dials(D, rng, n=100, R=4000, centre=True):
    """dials on half of the chromosomes predict, for a LEFT-OUT pair, the net shift on the other half. centre=True reads the dials in the middle window of each chromosome only: a species that merely moved its losses toward the ends then has NO different dial"""
    Dc = D[D.u.between(.4, .6)] if centre else D
    B = N2.shifts(D, "net").pivot(index="pair", columns="chrom", values="d"); ix = B.index; co = np.array(B.columns); gl, gg = (Dc.groupby(["pair", "chrom"])[c].mean().unstack().reindex(index=ix, columns=co).values for c in ("dL", "dG")); B = B.values; sg = rng.choice([-1., 1.], (R, len(ix))); o = 0.; nu = np.zeros(R); ab = []; r2 = {"L": 0., "G": 0.}
    for _ in range(n):
        q = rng.permutation(len(co)); A, C = q[: len(co) // 2], q[len(co) // 2:]; Z = np.c_[np.nanmean(gl[:, A], 1), np.nanmean(gg[:, A], 1)]; Z = Z / np.sqrt(np.nanmean(Z ** 2, 0)); y = np.nanmean(B[:, C], 1); k = np.isfinite(Z.sum(1) + y); z, v, s = Z[k], y[k], sg[:, k]
        def cv(z, Y): H = z @ np.linalg.pinv(z.T @ z) @ z.T; h = np.diag(H); P = (Y @ H - Y * h) / (1 - h); return (P * Y).sum(-1) / np.sqrt((P ** 2).sum(-1) * (Y ** 2).sum(-1))
        o += cv(z, v) / n; nu += cv(z, s * v) / n; ab.append(np.linalg.lstsq(z, v, rcond=None)[0]); r2["L"] += cv(z[:, :1], v) / n; r2["G"] += cv(z[:, 1:], v) / n
    ab = np.mean(ab, 0); return dict(r=o, null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= o)) / (R + 1), loss_only=r2["L"], gain_only=r2["G"], coef_loss=ab[0], coef_gain=ab[1], pairs=len(ix))
def profile(D, col):
    """position slope of the mean rate, relative to the mean rate, one value per pair"""
    D = D.assign(y=D["r" + col + "X"] + D["r" + col + "Y"], x=2 * np.abs(D.u - .5)); return D.groupby("pair").apply(lambda h: np.polyfit(h.x - h.x.mean(), h.y, 1)[0] / h.y.mean(), include_groups=False)
def fair(v, rng, B=20000): sg = rng.choice([-1, 1], (B, len(v))); return (1 + np.sum(np.abs(sg @ v.values) >= abs(v.sum()))) / (B + 1)
def synthetic(kind, rng, pairs=22, per=5):
    """known truth: 'dials' = common landscape, 'own' = every species has its own landscape and equal dials"""
    us = np.array([.02, .25, .5, .75, .98]); rows = []
    for p in range(pairs):
        L, G = rng.lognormal(np.log(.05), .35, 2), rng.lognormal(np.log(.03), .35, 2); s = np.zeros((2, 2))
        if kind == "own": L[:] = .05; G[:] = .03; s = rng.normal(0, .35, (2, 2))
        for c in range(16):
            loc = rng.normal(0, .25, (2, 2, 5)); x = 2 * np.abs(us - .5); l = [L[i] * np.exp(.8 * x + s[i, 0] * x + loc[i, 0]) for i in (0, 1)]; g = [G[i] * np.exp(-.2 * x + s[i, 1] * x + loc[i, 1]) for i in (0, 1)]
            for j in range(5): rows.append(dict(pair=p, chrom=f"c{c}", u=us[j], cov=.9, lossX=9e5 * l[0][j], lossY=9e5 * l[1][j], gainX=9e5 * g[0][j], gainY=9e5 * g[1][j], net=(g[0][j] - l[0][j]) - (g[1][j] - l[1][j]) + rng.normal(0, .01), control=False))
    D = pd.DataFrame(rows); D["loss"], D["gain"] = np.log((D.lossX + 500) / (D.lossY + 500)), np.log((D.gainX + 500) / (D.gainY + 500)); return D
if __name__ == "__main__":
    rng = np.random.default_rng(3); sh = lambda r: {a: round(float(b), 4) for a, b in r.items()}
    if sys.argv[1] == "synthetic":
        for kind in ("dials", "own"):
            o = [];
            for _ in range(40): D = synthetic(kind, rng); r = dials(prep(D), rng, 20, 1000); r2 = dials(prep(D), rng, 20, 1000, False); w = N2.S.test(N2.shifts(D, "loss"), B=1000, seed=1); o.append((r["r"], r["p"] < .05, r2["p"] < .05, w["p"] < .05 if "p" in w else np.nan))
            o = np.array(o, float); print(kind, "mean r", o[:, 0].mean().round(3), "D1 (dials at centre) passes", o[:, 1].mean().round(2), "dials over all windows passes", o[:, 2].mean().round(2), "rate test W2 passes", o[:, 3].mean().round(2))
        sys.exit()
    D = pd.read_csv("tables/nets_pair_windows.csv.gz"); D = prep(D[~D.control]); rows = [dict(test="D1", **dials(D, rng)), dict(test="dials over all windows (not a test)", **dials(D, rng, centre=False))]; l, g = profile(D, "loss"), profile(D, "gain"); rows += [dict(test="D2 loss profile", r=l.mean(), p=fair(l, rng), pairs=len(l)), dict(test="gain profile", r=g.mean(), p=fair(g, rng), pairs=len(g)), dict(test="D3 gain minus loss profile", r=(g - l).mean(), p=fair(g - l, rng), pairs=len(g))]
    for r in rows: print(r["test"], sh({a: b for a, b in r.items() if a != "test"}), flush=True)
    pd.DataFrame(rows).to_csv("tables/two_dials.csv", index=False)
