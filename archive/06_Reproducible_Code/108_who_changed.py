"""108_who_changed.py -- EXPLORATORY. In each episode, which of the two species changed? Up to four species outside the pair (closest first, farther from both than they are from each other, and equally distant from both within 10%) are compared with each. If A changed and B did not, the shift outsider -> A is large for every outsider, and outsider -> B is near zero.
Also: does the shift seen by one outsider agree with that seen by another? Groups with a tree file only."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); E = importlib.import_module("97_episodic"); M85 = E.M85; P, S, C6 = M85.P, M85.S, M85.C6; d = pd.read_csv("tables/episodic_pairs_named.csv"); rows = []
for g in ("lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"):
    q = d[(d.group == g) & (d.post > .8)]
    if not len(q): continue
    p = C6.load(g)[1]; T = S.TREES[g.replace("_new", "")](); sp = sorted(x for x in p.species.unique() if x in T.ix); pr = S.disjoint_pairs(T, sorted(p.species.unique())); V = T.vcv(sp); t = np.diag(V); D = pd.DataFrame(t[:, None] + t[None] - 2 * V, index=sp, columns=sp); H = {s: x.drop_duplicates("gene").set_index("gene")[["chrom", "mid"]] for s, x in p.groupby("species")}
    def shift(a, b):
        f = P.pair_frame(H[a], H[b], 0)
        if f is None or len(M85.slopes(f)) < 4: return None
        r = E.summarise(f, g); return (r[0]["m"], r[0]["V"]) if r else None
    for r in q.itertuples():
        a, b, _ = pr[r.pair]; o = [x for x in sp if x not in (a, b) and D.loc[x, a] > 1.05 * D.loc[a, b] and abs(D.loc[x, a] - D.loc[x, b]) < .1 * D.loc[x, a]]; o = sorted(o, key=lambda x: D.loc[x, a])[:4]; ma, mb = [], []
        for x in o:
            u, v = shift(x, a), shift(x, b)
            if u and v: ma.append(u[0]); mb.append(v[0])
        if not ma: continue
        A, B = np.mean(ma), np.mean(mb); w = abs(A) / (abs(A) + abs(B)); rows.append(dict(group=g, a=r.a, b=r.b, m=r.m, outsiders=len(ma), to_a=A, to_b=B, spread_a=np.ptp(ma), spread_b=np.ptp(mb), sum_check=B - A, share_a=w, changed=r.a if w > .67 else r.b if w < .33 else "both or unclear"))
R = pd.DataFrame(rows); R.to_csv("tables/who_changed.csv", index=False); print(R.round(3).to_string()); print("one species carries at least two thirds: %d of %d" % ((R.changed != "both or unclear").sum(), len(R)), "| direct shift against the difference of outsider shifts, r = %.2f" % np.corrcoef(R.m, R.sum_check)[0, 1])
c = [(r.to_a if r.changed == r.a else r.to_b) for r in R.itertuples() if r.changed != "both or unclear"]; print("in the changed species, ends grew in %d and shrank in %d" % (np.sum(np.array(c) > 0), np.sum(np.array(c) < 0)))
