"""110_two_ends.py -- runs FROZEN_PLAN_TWO_ENDS.md. Do the two ends of one chromosome change together?"""
import importlib, sys, numpy as np, pandas as pd, pairwise as P, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); _old = P.pair_frame
def pair_halves(a, b, k=0, t=np.nan, mingene=40):
    """pairwise.pair_frame plus 'half' (0, 1 in species a), only regions lying in matching halves of both species"""
    f = _old(a, b, k, t, mingene)
    if f is None: return None
    ix = a.index.intersection(b.index); a, b = a.loc[ix].copy(), b.loc[ix].copy()
    for q in (a, b): e = q.groupby("chrom").mid.agg(["min", "max"]); q["v"] = (q.mid - q.chrom.map(e["min"])) / (q.chrom.map(e["max"]) - q.chrom.map(e["min"])).clip(lower=1)
    a = a.sort_values(["chrom", "mid"]); B = b.reindex(a.index); rk = b.sort_values(["chrom", "mid"]).assign(r=np.arange(len(b))).r.reindex(a.index).values; i = np.arange(len(a) - 1); ok = (a.chrom.values[i] == a.chrom.values[i + 1]) & (B.chrom.values[i] == B.chrom.values[i + 1]) & (np.abs(rk[i] - rk[i + 1]) == 1); i = i[ok]; la = np.maximum(a.mid.values[i + 1] - a.mid.values[i], 1.); lb = np.maximum(np.abs(B.mid.values[i + 1] - B.mid.values[i]), 1.); m = (la >= 1000) & (lb >= 1000); i = i[m]
    g = pd.DataFrame(dict(c=a.chrom.values[i], d=B.chrom.values[i], z=(np.log(lb) - np.log(la))[m], va=(a.v.values[i] + a.v.values[i + 1]) / 2, vb=(B.v.values[i] + B.v.values[i + 1]) / 2)); g = g[g.d == g.c.map(g.groupby("c").d.agg(lambda x: x.mode()[0]))]; assert len(g) == len(f) and np.allclose(g.z.values, f.z.values); f = f.reset_index(drop=True); g = g.reset_index(drop=True)
    s = g.groupby("c").apply(lambda h: np.sign(np.sum((h.va - h.va.mean()) * (h.vb - h.vb.mean())))); vb = np.where(g.c.map(s) < 0, 1 - g.vb, g.vb); f["half"] = (g.va >= .5).astype(int); f["xa"] = g.va; return f[(g.va >= .5).values == (vb >= .5)]
def half_slopes(F, mn=6):
    """slope on closeness to the half's own end, chromosome by chromosome and half by half; only chromosomes with both halves"""
    out = []
    for (k, c, h), q in F.groupby(["pair", "c", "half"]):
        if len(q) < mn: continue
        z = q.z.clip(*np.percentile(q.z, [5, 95])).values; x = 1 - 2 * q.u.values; l = q.ll.values
        if np.std(x) < .1: continue
        M = np.c_[np.ones(len(q)), l - l.mean(), x - x.mean()]; b, *_ = np.linalg.lstsq(M, z, rcond=None); e = z - M @ b; v = np.sum(e ** 2) / (len(q) - 3) * np.linalg.pinv(M.T @ M)[-1, -1]; out.append((k, c, h, len(q), b[-1], v))
    B = pd.DataFrame(out, columns="pair chrom half n pos v".split()); B = B[B.groupby(["pair", "chrom"]).half.transform("size") == 2]; B = B[B.groupby("pair").chrom.transform("nunique") >= 4].copy()
    B["d"] = B.pos / np.sqrt(np.maximum(B.v, B.groupby("pair").v.transform("median") * .1) + B.groupby("pair").pos.transform(lambda x: (1.4826 * np.median(np.abs(x))) ** 2)); B["d"] /= np.sqrt(B.groupby("pair").d.transform(lambda x: np.mean(x ** 2))); return B
def parts(B):
    """per species pair: L, R arrays"""
    w = B.pivot_table(index=["pair", "chrom"], columns="half", values="d"); return [(h[0].values, h[1].values) for _, h in w.groupby(level=0)]
def stat(X):
    wi = np.array([np.mean(l * r) for l, r in X]); n = np.array([len(l) for l, _ in X]); ac = np.array([((l + r).sum() ** 2 - ((l + r) ** 2).sum()) / (4 * len(l) * (len(l) - 1)) for l, r in X]); return wi, ac, n
def analyse(X, lab, B=10000, seed=1):
    rng = np.random.default_rng(seed); wi, ac, n = stat(X); W, A = np.average(wi, weights=n), np.average(ac, weights=n); z1, z2 = [], []
    for _ in range(B):
        f = [rng.choice([-1, 1], len(l)) for l, _ in X]; g = [rng.choice([-1, 1], len(l)) for l, _ in X]; z1.append(np.average([((s := (l + r) * q).sum() ** 2 - (s ** 2).sum()) / (4 * len(l) * (len(l) - 1)) for (l, r), q in zip(X, f)], weights=n)); z2.append(np.average([np.mean(l * r * q) for (l, r), q in zip(X, g)], weights=n))
    i = rng.integers(0, len(X), (10000, len(X))); bw = (wi * n)[i].sum(1) / n[i].sum(1); ba = (ac * n)[i].sum(1) / n[i].sum(1); q = bw / np.where(ba > 0, ba, np.nan); r = dict(set=lab, pairs=len(X), chromosomes=int(n.sum()), within=W, within_lo=np.percentile(bw, 2.5), within_hi=np.percentile(bw, 97.5), across=A, across_lo=np.percentile(ba, 2.5), across_hi=np.percentile(ba, 97.5), Q=W / A, Q_lo=np.nanpercentile(q, 2.5), Q_hi=np.nanpercentile(q, 97.5), undefined=np.mean(ba <= 0), p_across=(1 + np.sum(np.array(z1) >= A)) / (B + 1), p_within=(1 + np.sum(np.array(z2) >= W)) / (B + 1)); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in r.items()}, flush=True); return r
def frames():
    P.pair_frame = pair_halves; FR = M85.group_frames(); P.pair_frame = _old; return FR
if __name__ == "__main__":
    FR = frames(); pd.to_pickle(FR, "inputs/frames_halves.pkl"); H = {g: half_slopes(F) for g, F in FR.items()}; print("design:", {g: (B.pair.nunique(), len(B) // 2) for g, B in H.items()})
    if sys.argv[1] == "open": pd.concat([B.assign(group=g) for g, B in H.items()]).to_csv("tables/two_ends_units.csv", index=False); rows = [analyse(sum([parts(B) for g, B in H.items() if g != "lep"], []), "pooled without Lepidoptera (decides)")] + [analyse(parts(B), g, B=2000) for g, B in H.items() if B.pair.nunique() >= 4]; pd.DataFrame(rows).to_csv("tables/two_ends.csv", index=False)
