"""117_share_calibration.py -- (A) is the shared fraction of 116 unbiased? Shifts are simulated on the real designs (same chromosomes, same sampling variances) with known shared and specific parts, normal or heavy-tailed. (B) pooled shared fraction over 15 groups. (C) how well relatives predict the placement index of a species: leave one species out, Brownian motion on the tree. (D) reliability expected for half a genome from single-chromosome values (Spearman-Brown) against that observed."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); C = importlib.import_module("116_components"); T = importlib.import_module("112_trait"); rng = np.random.default_rng(0); rows = []
for g in ("lep", "fishes", "birds", "mammals", "plants", "insects", "squamates"):
    P = C.comp(C.FR[g]); a, b = C.fit(P); tot = a + b
    for f in (0., .2, .4, .7):
        for tail in ("normal", "t3"):
            e = []
            for _ in range(12 if g != "lep" else 6):
                dr = (lambda n: rng.standard_normal(n)) if tail == "normal" else (lambda n: rng.standard_t(3, n) / np.sqrt(3)); Q = [(dr(1)[0] * np.sqrt(f * tot * s) + rng.standard_normal(len(x)) * np.sqrt((1 - f) * tot * s + v), v, s) for x, v, s in P]; x = C.fit(Q); e.append(x[0] / x.sum())
            rows.append(dict(group=g, true=f, tail=tail, estimate=np.mean(e), sd=np.std(e)))
R = pd.DataFrame(rows); R.to_csv("tables/share_calibration.csv", index=False); print(R.pivot_table(index=["tail", "true"], columns="group", values="estimate").round(2).to_string()); c = pd.read_csv("tables/components.csv"); v = ((c.hi - c.lo) / 3.92) ** 2; w = 1 / v; m = np.sum(w * c.share) / w.sum(); Q = np.sum(w * (c.share - m) ** 2); t2 = max(0, (Q - len(c) + 1) / (w.sum() - np.sum(w ** 2) / w.sum())); w = 1 / (v + t2); m = np.sum(w * c.share) / w.sum(); s = 1 / np.sqrt(w.sum()); print("pooled shared fraction %.3f (%.3f to %.3f), between-group SD %.3f" % (m, m - 1.96 * s, m + 1.96 * s, np.sqrt(t2))); pd.DataFrame([dict(share=m, lo=m - 1.96 * s, hi=m + 1.96 * s, sd=np.sqrt(t2))]).to_csv("tables/share_pooled.csv", index=False); out = []
for g in ("lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
    sp, E, se, tr, _ = T.trait(g); V = tr.vcv(sp); V = V / V.max(); th, _ = T.fit("BM", E, se, V); K = T.lik(th, "BM", E, se, V)[1]; I = np.linalg.inv(K); o = np.ones(len(E)); mu = o @ I @ E / (o @ I @ o); r = E - mu; pr = E - (I @ r) / np.diag(I); z = (E - pr) * np.sqrt(np.diag(I)); out.append(dict(group=g, species=len(E), R2=1 - np.sum((E - pr) ** 2) / np.sum((E - E.mean()) ** 2), r=np.corrcoef(E, pr)[0, 1], coverage95=np.mean(np.abs(z) < 1.96)))
O = pd.DataFrame(out); O.to_csv("tables/trait_prediction.csv", index=False); print(O.round(3).to_string())
