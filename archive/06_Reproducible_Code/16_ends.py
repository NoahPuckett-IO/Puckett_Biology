"""16_ends.py [GROUP:k ...] -- EXPLORATORY (first set), replication (new species): do regions near chromosome ends change size together across different chromosomes? Only pairs on DIFFERENT chromosomes are used."""
import sys; A = sys.argv[1:]; import regions as G, pandas as pd, numpy as np, warnings; warnings.filterwarnings("ignore"); sys.argv = ["x"]; exec(open(G.H + "/08_axes.py").read().split("for g, k in (")[0]); rows = []; rng = np.random.default_rng(0)
for a in A or ["lep:4", "fishes:1", "birds:1", "mammals:1", "fishes_new:1", "birds_new:1", "mammals_new:1"]:
    g, k = a.split(":"); k = int(k); W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; X = G.blocks(W, ch, k) if k > 1 else W; X = X.loc[:, X.notna().sum() >= min(30, .5 * len(W))]; z = covs(g, k).reindex(X.columns); q = p[p.species.isin(X.index)]; first = [(ch[c[0]][c[1]] if k > 1 else c).split("|")[0] for c in X.columns]; M = q.pivot_table(index="species", columns="gene", values="chrom", aggfunc="first").reindex(columns=first).values; cod = pd.factorize(M.astype(str).ravel())[0].reshape(M.shape); ok = pd.notna(M); n = len(first); same = np.zeros((n, n), np.float32)
    for i in range(n): o = ok & ok[:, [i]]; same[i] = (o & (cod == cod[:, [i]])).sum(0) / np.maximum(o.sum(0), 1)
    grp = np.full(n, -1); t = 0
    for i in range(n):
        if grp[i] < 0: grp[(same[i] >= .8) & (grp < 0)] = t; grp[i] = t; t += 1
    for use in ([], ["ll"], ["ll", "rl"]):
        cur["Z"] = z; cur["use"] = use; R = (patched if use else rel0)(X)[1]; C = np.nan_to_num(R.corr(min_periods=C6.MINP).values); e = (z.pos < .15).values; D = same <= .2
        def f(w): E1, M1 = w * e, w * ~e; s = lambda a, b: (a @ (C * D) @ b) / (a @ D @ b); return s(E1, E1) , s(E1, M1), s(M1, M1)
        o = f(np.ones(n)); bs = []
        for _ in range(300): cnt = np.bincount(rng.integers(0, t, t), minlength=t); w = cnt[grp].astype(float); bs.append(f(w)) if (w * e).sum() > 5 else None
        bs = np.array(bs); d = bs[:, 0] - bs[:, 1]; rows.append(dict(group=g, removed="+".join(use) or "nothing", end_regions=int(e.sum()), end_end=o[0], end_middle=o[1], middle_middle=o[2], contrast=o[0] - o[1], lo=np.percentile(d, 2.5), hi=np.percentile(d, 97.5))); print({x: (round(float(y), 3) if not isinstance(y, str) else y) for x, y in rows[-1].items()}, flush=True)
pd.DataFrame(rows).to_csv(G.H + "/tables/ends%s.csv" % ("_insects" + ("" if C6.MINP == 20 else "_min%d" % C6.MINP) if A else ""), index=False)
