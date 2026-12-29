"""133_specifications.py -- does agreement between chromosomes depend on choices of the analyst? 72 specifications on the same species pairs (15 groups, as in 116), each with the plain sign statistic of the external audit: the share of chromosome pairs, within a species pair, whose shifts have the same sign (50% if chromosomes are independent), averaged over species pairs; null: fair signs. Needs no variance model at all.
Choices: region length held constant by a line, by 5 classes, or not at all; position as share of the chromosome, as rank of the region, or as log distance from the end; extreme ratios clipped or not; at least 8 or 20 regions; all regions or only those of at least 20 kb in the mean. Then: resampling whole taxonomic ORDERS instead of species pairs; and the same statistic for two assemblies of one species."""
import importlib, itertools, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); C = importlib.import_module("116_components"); FR = {**C.FR, **C.NW}; rng = np.random.default_rng(0)
def units(F, ctrl, posn, clip, mn, big):
    out = []
    for (k, c), h in F.groupby(["pair", "c"], sort=False):
        if big: h = h[h.ll.values >= np.log(2e4)]
        n = len(h)
        if n < mn: continue
        z = h.z.values; l = h.ll.values; x = dict(share=lambda: 1 - 2 * h.u.values, rank=lambda: -np.argsort(np.argsort(h.u.values)) / n, log=lambda: -h.bp.values)[posn]()
        if x.std() < (.1 if posn != "log" else .05): continue
        if clip: z = np.clip(z, *np.percentile(z, [5, 95]))
        M = [np.ones(n), x - x.mean()]
        if ctrl == "line": M.append(l - l.mean())
        if ctrl == "classes":
            q = pd.qcut(l, min(5, max(2, n // 5)), labels=False, duplicates="drop"); M += [(q == j) * 1. for j in range(1, int(q.max()) + 1)]
        M = np.column_stack(M)
        if n - M.shape[1] < 4: continue
        out.append((k, np.linalg.lstsq(M, z, rcond=None)[0][1]))
    return pd.DataFrame(out, columns=["pair", "b"])
def signs(U):
    g = U.assign(p=U.b > 0).groupby("pair").p.agg(["sum", "size"]); g = g[g["size"] >= 4]; k, n = g["sum"].values, g["size"].values; return pd.Series(1 - 2 * k * (n - k) / (n * (n - 1)), index=g.index), n
def pnull(o, n, B=20000):
    k = rng.binomial(n, .5, size=(B, len(n))); s = np.mean(1 - 2 * k * (n - k) / (n * (n - 1)), axis=1); return (1 + np.sum(s >= o)) / (B + 1)
if __name__ == "__main__":
    rows = []
    for sp in itertools.product(("line", "classes", "none"), ("share", "rank", "log"), (True, False), (8, 20), (False, True)):
        S_, N_, G_ = [], [], []
        for g, F in FR.items(): s, n = signs(units(F, *sp)); S_.append(s.values); N_.append(n); G_ += [g] * len(s)
        s, n = np.concatenate(S_), np.concatenate(N_); r = dict(zip(("length", "position", "clipped", "min_regions", "only_20kb"), sp)); r.update(pairs=len(s), agreement=s.mean(), p=pnull(s.mean(), n), groups_above_half=int(sum(x.mean() > .5 for x in S_ if len(x))), groups=sum(len(x) > 0 for x in S_)); rows.append(r)
    D = pd.DataFrame(rows); D.to_csv("tables/specifications.csv", index=False); print(len(D), "specifications; agreement %.4f to %.4f, median %.4f; largest P %.5f; groups above one half, fewest %d of %d" % (D.agreement.min(), D.agreement.max(), D.agreement.median(), D.p.max(), D.groups_above_half.min(), D.groups.max())); print(D.sort_values("agreement").head(4).to_string()); print(D.groupby("length").agreement.mean().round(4).to_dict(), D.groupby("position").agreement.mean().round(4).to_dict(), D.groupby("min_regions").agreement.mean().round(4).to_dict())
    base = ("line", "share", True, 8, False); o = []
    for g, F in FR.items(): s, n = signs(units(F, *base)); o.append(dict(group=g, pairs=len(s), agreement=s.mean(), p=pnull(s.mean(), n)))
    O = pd.DataFrame(o); O.to_csv("tables/sign_agreement.csv", index=False); print(O.round(4).to_string())
    # taxonomic orders as units (vertebrate groups with named pairs)
    nm = pd.read_csv("tables/episodic_pairs_named.csv"); sc = pd.read_csv(C.G.R0 + "/data/species.csv", low_memory=False); sc["k"] = sc.species.str.split().str[:2].str.join(" "); od = sc.drop_duplicates("k").set_index("k")["order"]; R = []
    for g in nm.group.unique():
        if g not in FR: continue
        s, n = signs(units(FR[g], *base)); q = nm[nm.group == g].drop_duplicates("pair").set_index("pair"); nmz = q.a.reindex(s.index).astype(object).where(lambda v: v.notna(), ""); a = pd.Series([" ".join(str(v).replace("_", " ").split()[:2]) for v in nmz], index=s.index); R.append(pd.DataFrame(dict(group=g, s=s.values, order=od.reindex(a.values).values)))
    R = pd.concat(R).dropna(); m = R.groupby("order").s.agg(["mean", "size"]); b = [m["mean"].values[i].mean() for i in rng.integers(0, len(m), (5000, len(m)))]; w = [np.average(m["mean"].values[i], weights=m["size"].values[i]) for i in rng.integers(0, len(m), (5000, len(m)))]; print("orders", len(m), "pairs", len(R), "| each order counts once: %.4f (%.4f to %.4f) | weighted by pairs %.4f (%.4f to %.4f) | orders above one half %d" % (m["mean"].mean(), *np.percentile(b, [2.5, 97.5]), R.s.mean(), *np.percentile(w, [2.5, 97.5]), (m["mean"] > .5).sum())); m.reset_index().to_csv("tables/sign_agreement_orders.csv", index=False)
