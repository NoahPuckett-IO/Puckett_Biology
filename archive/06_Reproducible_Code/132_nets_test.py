"""132_nets_test.py summarise|design|open -- frozen test of placement in birds from whole-genome ALIGNMENTS (UCSC nets on chicken), without gene annotation, with losses and gains separated. See FROZEN_PLAN_ALIGNMENTS.md.
A window is 1 Mb of chicken sequence. For a species, level-1 fills say what is aligned; level-2 gaps are chicken bases missing in the species (t) and species bases missing in chicken (q). Between two gaps, aligned blocks of unequal length reveal short gains (the net lists only gaps in chicken).
Pair (X, Y), window w, only chicken bases covered by fills of BOTH:
 net  = log( length in X / length in Y ); unknown bases (N) in X or Y removed
 loss = log( chicken bases lost in X but present in Y / lost in Y but present in X ). Clean losses only: no N, no tandem repeat, 10 bp to 5 kb, at most 5 bp of other sequence in the gap. Since chicken and the sister species both have the sequence, the change is a loss.
 gain = log( bases gained in X only / gained in Y only ): blocks 10 bp to 5 kb longer than in chicken, with no block in the sister species that overlaps and has the same excess (within 3 bp or 10%).
A uniform difference in rate between X and Y adds a constant to loss and gain and cancels in the slope."""
import importlib, sys, os, numpy as np, pandas as pd, scipy.optimize as so, warnings; warnings.filterwarnings("ignore"); S = importlib.import_module("50_shift"); N = importlib.import_module("131_nets_download"); Wd = 1_000_000; PS = 500.
ALIAS = dict(Anas_platyrhynchos="Anas_poecilorhyncha", Aquila_chrysaetos="Aquila_verreauxii", Colius_striatus="Colius_colius", Taeniopygia_guttata="Lonchura_striata")
def load(code): return {(c, u): (s, D) for c, s, u, tr, D in pd.read_pickle(f"inputs/nets/{code}.pkl") if len(D) and not tr}
def parse(s, D):
    """coverage mask, gaps, blocks of one species in one window"""
    cov = np.zeros(Wd, bool)
    for a, b in D[D.level == 1][["tStart", "tEnd"]].values: cov[max(0, a - s):max(0, min(b - s, Wd))] = True
    g = D[(D.level == 2) & (D.type == "gap")].sort_values("tStart"); ts, te = g.tStart.values - s, g.tEnd.values - s; q = (g.qEnd - g.qStart).values; qn = np.maximum(g.qN.values, 0); trf = np.maximum(g.tTrf.values, 0); tn = np.maximum(g.tN.values, 0); st = g.strand.values; qs, qe, nm, ch = g.qStart.values, g.qEnd.values, g.qName.values, g.chainId.values
    i = np.arange(len(g) - 1); same = nm[i] == nm[i + 1]; tb = ts[i + 1] - te[i]; qb = np.where(st[i] == "+", qs[i + 1] - qe[i], qs[i] - qe[i + 1]); ok = same & (qb >= 0) & (tb >= 0) & (np.abs(qb - tb) <= 5000); B = np.c_[te[i], ts[i + 1], qb - tb][ok]; return cov, np.c_[ts, te, q, qn, trf, tn], B
def mask(iv):
    m = np.zeros(Wd, bool)
    for a, b in iv: m[max(0, int(a)):max(0, min(int(b), Wd))] = True
    return m
def compare(X, Y):
    """one window of a pair"""
    (cx, gx, bx), (cy, gy, by) = X, Y; both = cx & cy
    if both.mean() < .6: return None
    inb = lambda p: both[np.clip(p.astype(int), 0, Wd - 1)] & (p >= 0) & (p < Wd); L = []; F = []
    for g, b in ((gx, bx), (gy, by)):
        k = inb(g[:, 0]) & inb(g[:, 1] - 1) & ((g[:, 1] - g[:, 0]) <= 50000) & (g[:, 2] <= 50000); h = b[inb(b[:, 0]) & inb(b[:, 1] - 1)]; L.append(both.sum() - (g[k, 1] - g[k, 0]).sum() + (g[k, 2] - g[k, 3]).clip(0).sum() + h[:, 2].sum()); c = k & (g[:, 3] == 0) & (g[:, 5] == 0) & (g[:, 4] == 0) & ((g[:, 1] - g[:, 0]) >= 10) & ((g[:, 1] - g[:, 0]) <= 5000) & (g[:, 2] <= 5); F.append((mask(g[c, :2]), mask(g[:, :2]), h[h[:, 2] >= 10]))
    lx, ly = (F[0][0] & ~F[1][1] & both).sum(), (F[1][0] & ~F[0][1] & both).sum(); G = []
    for a, b in ((F[0][2], F[1][2]), (F[1][2], F[0][2])):
        t = 0.
        for s, e, d in a:
            o = b[(b[:, 0] < e) & (b[:, 1] > s)]
            if not (len(o) and np.any(np.abs(o[:, 2] - d) <= max(3, .1 * d))): t += d
        G.append(t)
    return dict(cov=both.mean(), net=np.log(L[0] / L[1]), lossX=lx, lossY=ly, gainX=G[0], gainY=G[1], loss=np.log((lx + PS) / (ly + PS)), gain=np.log((G[0] + PS) / (G[1] + PS)))
def single(X):
    c, g, b = X
    if c.mean() < .6: return None
    k = (g[:, 1] - g[:, 0] <= 50000) & (g[:, 2] <= 50000) & (g[:, 0] >= 0) & (g[:, 1] <= Wd); return dict(cov=c.mean(), size=np.log((c.sum() - (g[k, 1] - g[k, 0]).sum() + (g[k, 2] - g[k, 3]).clip(0).sum() + b[:, 2].sum()) / c.sum()))
def birdpairs():
    T = S.TREES["birds"](); nm = {a: ALIAS.get(b, b) for a, b in N.BIRDS.items()}; back = {v: k for k, v in nm.items()}; return T, nm, [(back[a], back[b], t) for a, b, t in S.disjoint_pairs(T, list(nm.values()))]
def summarise():
    P = {}; one = []; rows = []; T, nm, pr = birdpairs()
    for a in list(N.BIRDS) + sum(map(list, N.CONTROL), []):
        if not os.path.exists(f"inputs/nets/{a}.pkl"): continue
        P[a] = {k: parse(s, D) for k, (s, D) in load(a).items()}
        for (c, u), v in P[a].items():
            r = single(v)
            if r: one.append(dict(code=a, species=N.BIRDS.get(a, a), chrom=c, u=u, **r))
    for k, (a, b, t) in enumerate(pr + [(x, y, 0.) for x, y in N.CONTROL]):
        if a not in P or b not in P: continue
        for q in sorted(set(P[a]) & set(P[b])):
            r = compare(P[a][q], P[b][q])
            if r: rows.append(dict(pair=k, a=a, b=b, time=t, control=k >= len(pr), chrom=q[0], u=q[1], **r))
    pd.DataFrame(one).to_csv("tables/nets_species_windows.csv.gz", index=False); pd.DataFrame(rows).to_csv("tables/nets_pair_windows.csv.gz", index=False)
def shifts(D, col, mn=4):
    out = []
    for (k, c), h in D.groupby(["pair", "chrom"]):
        x = 2 * np.abs(h.u.values - .5); y = h[col].values
        if len(h) < mn or x.std() < .1: continue
        out.append((k, c, np.polyfit(x - x.mean(), y, 1)[0]))
    B = pd.DataFrame(out, columns="pair chrom d".split()); B = B[B.groupby("pair").d.transform("size") >= 8]; m = 3 * 1.4826 * B.groupby("pair").d.transform(lambda v: np.median(np.abs(v))); B["d"] = B.d.clip(-m, m); return B
def halves_r(B1, B2, rng, n=100, R=4000):
    """does the shift in quantity 1 on half of the chromosomes predict quantity 2 on the OTHER half, over pairs? null: whole pairs change sign"""
    P1, P2 = (B.pivot(index="pair", columns="chrom", values="d") for B in (B1, B2)); ix = P1.index.intersection(P2.index); co = P1.columns.intersection(P2.columns); P1, P2 = P1.loc[ix, co].values, P2.loc[ix, co].values; P1, P2 = (p / np.sqrt(np.nanmean(p ** 2, axis=1, keepdims=True)) for p in (P1, P2)); sg = rng.choice([-1, 1], (R, len(ix))); o = 0.; nu = np.zeros(R)
    for _ in range(n):
        q = rng.permutation(len(co)); a, b = np.nanmean(P1[:, q[: len(co) // 2]], 1), np.nanmean(P2[:, q[len(co) // 2:]], 1); ok = np.isfinite(a + b); d = np.sqrt((a[ok] ** 2).sum() * (b[ok] ** 2).sum()); o += (a[ok] * b[ok]).sum() / d / n; nu += (sg[:, ok] * a[ok] * b[ok]).sum(1) / d / n
    return o, (1 + np.sum(np.abs(nu) >= abs(o))) / (R + 1)
def inherit(rng, B=20, R=2000, sizeout=False):
    """W4: placement index of a species predicted from all OTHER species, across different chromosomes (as in 124)"""
    I = importlib.import_module("124_core"); D = pd.read_csv("tables/nets_species_windows.csv.gz"); D = D[D.code.isin(N.BIRDS)]; D["w"] = D.chrom + "_" + D.u.astype(str); W = D.pivot(index="code", columns="w", values="size"); W = W.loc[W.notna().mean(1) > .6, W.notna().mean() > .6]; Y = W.sub(W.mean(1), axis=0); sz = Y * 0; Y = Y - Y.mean(); lo, hi = np.nanpercentile(Y, [2, 98]); Y = Y.clip(lo, hi); ch = np.array([c.split("_")[0] for c in W.columns]); x = np.array([2 * abs(float(c.split("_")[1]) - .5) for c in W.columns]); T, nm, _ = birdpairs(); V = T.vcv([nm[a] for a in W.index]); V = V / V.max(); V = (V - V.min()) / (V - V.min()).max(); uc = np.unique(ch); P0 = np.array([rng.permutation(len(W)) for _ in range(R)]); o = []; nu = []
    def ix(m):
        e = []
        for y in Y.values: k = np.isfinite(y) & m; e.append(np.polyfit(x[k], y[k], 1)[0] if k.sum() > 8 else np.nan)
        return np.array(e)
    Rw = W.sub(W.mean(), axis=1).values
    for _ in range(B):
        h = np.isin(ch, rng.permutation(uc)[: len(uc) // 2]); e1, e2, s1, s2 = ix(h), ix(~h), np.nanmean(Rw[:, h], 1), np.nanmean(Rw[:, ~h], 1)
        if sizeout: e1, e2 = I.gls(e1, s2, V), I.gls(e2, s1, V)
        e1 = e1 - e1.mean(); K = I.loo(V, e1)[0]; c = lambda A, B: (lambda a, b: (a * b).sum(-1) / np.sqrt((a * a).sum(-1) * (b * b).sum(-1)))(A - A.mean(-1, keepdims=True), B - B.mean(-1, keepdims=True)); o.append(c(K @ e1, e2)); nu.append(c(e1[P0] @ K.T, e2[P0]))
    nu = np.mean(nu, 0); return dict(species=len(W), r=np.mean(o), null_95=np.percentile(nu, 95), p=(1 + np.sum(nu >= np.mean(o))) / (R + 1))
if __name__ == "__main__":
    if sys.argv[1] == "summarise": summarise(); sys.exit()
    D = pd.read_csv("tables/nets_pair_windows.csv.gz"); Q = D[~D.control]; B0 = shifts(Q, "net"); print("bird pairs", Q.pair.nunique(), "usable", B0.pair.nunique(), "chromosomes", len(B0), "control pairs", D[D.control].pair.nunique(), "median windows per pair", Q.groupby("pair").size().median(), "median both-covered", round(Q["cov"].median(), 3))
    if sys.argv[1] != "open": sys.exit()
    rng = np.random.default_rng(0); rows = []
    for lab, col in (("W1", "net"), ("W2", "loss"), ("W3", "gain")):
        r = dict(test=lab, what=col, **S.test(shifts(Q, col), B=10000, seed=1)); rows.append(r); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in r.items()}, flush=True)
        r = dict(test="control " + lab, what=col, **S.test(shifts(D[D.control], col), B=10000, seed=1)); rows.append(r); print({a: round(float(b), 4) if not isinstance(b, str) else b for a, b in r.items()}, flush=True)
    r = dict(test="W4", what="inheritance across chromosomes", **inherit(rng)); rows.append(r); print(r, flush=True); r = dict(test="W5", what="inheritance, size removed", **inherit(rng, sizeout=True)); rows.append(r); print(r, flush=True)
    for a, b in (("net", "net"), ("loss", "net"), ("gain", "net"), ("loss", "gain")): x, p = halves_r(shifts(Q, a), shifts(Q, b), rng); rows.append(dict(test="link", what=f"{a} on one half, {b} on the other", coordination=x, p=p)); print(a, b, round(x, 3), round(p, 4), flush=True)
    pd.DataFrame(rows).to_csv("tables/nets_test.csv", index=False)
