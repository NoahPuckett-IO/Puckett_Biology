"""130_noise_free_share.py -- answer to the external audit, point 4: the 39% rests on assumed sampling variances. Here the shared part is estimated WITHOUT any sampling variance.
Regions of one chromosome are dealt to two halves in alternating blocks along the chromosome (block = 1, 3 or 5 regions; with 5, the region next to a border is left out). Each half gives its own slope. Products of the two halves of ONE chromosome estimate the true variance of a chromosome's shift (shared + specific): errors of disjoint regions multiply to zero on average. Products across DIFFERENT chromosomes estimate the shared part. Share = ratio. Weights use only the design (number and spread of regions), never the outcome.
If neighbouring regions share local change, the two halves of one chromosome share it too; that inflates the denominator and makes the share too LOW. Wider blocks and gaps reduce this.
Second: in the likelihood of 116 the sampling variance is multiplied by a factor f that is ESTIMATED, and compared with block-jackknife variances (blocks of 5 regions), which allow for correlated neighbours."""
import importlib, sys, numpy as np, pandas as pd, scipy.optimize as so, warnings; warnings.filterwarnings("ignore"); C = importlib.import_module("116_components"); FR = {**C.FR, **C.NW}
def prep(F):
    out = []; r = F.z - F.groupby(["pair", "c"]).z.transform("median"); s2 = r.groupby(F.pair).apply(lambda x: np.mean(np.clip(x, *np.percentile(x, [5, 95])) ** 2))
    for k, h in F.groupby("pair"):
        if s2[k] <= 1e-4: continue
        L = []
        for c, q in h.groupby("c"):
            x = 1 - 2 * q.u.values
            if len(q) < 8 or x.std() < .1: continue
            L.append((np.clip(q.z.values, *np.percentile(q.z, [5, 95])), q.ll.values, x))
        if len(L) >= 4: out.append((k, s2[k], L))
    return out
def sl(y, l, x):
    M = np.c_[np.ones(len(y)), l - l.mean(), x - x.mean()]; Q = np.linalg.pinv(M.T @ M); b = Q @ M.T @ y; return b[2], Q[2, 2]
def halves(y, l, x, B, gap, off):
    i = np.arange(len(y)); blk = (i + off) // B; pos = (i + off) % B; ok = np.ones(len(y), bool) if not gap else (pos > 0); return [(blk % 2 == h) & ok for h in (0, 1)]
TAU = .3
def stats(P, B=1, gap=False):
    """per pair: numerator and denominator of the shared and the total variance"""
    rows = []
    for k, s, L in P:
        N = T = wN = 0.; ne = []
        for off in (range(B) if B > 1 else (0,)):
            b = []; w = []
            for y, l, x in L:
                r = []
                for m in halves(y, l, x, B, gap, off):
                    if m.sum() < 4 or x[m].std() < .1: r = None; break
                    r.append(sl(y[m], l[m], x[m]))
                if r: b.append([r[0][0], r[1][0]]); w.append(1 / ((r[0][1] + r[1][1]) / 2 + TAU))
            if len(b) < 4: continue
            b = np.array(b) / np.sqrt(s); w = np.array(w); w = w / w.sum(); m = b.mean(1); W = np.outer(w, w); np.fill_diagonal(W, 0); N += (W * np.outer(m, m)).sum() / W.sum(); T += (w * b[:, 0] * b[:, 1]).sum(); wN += 1; ne.append(1 / np.sum(w ** 2))
        if wN: rows.append((k, N / wN, T / wN, np.mean(ne)))
    return np.array(rows)
def ratio(R, w=None): w = R[:, 3] if w is None else w; return (w * R[:, 1]).sum() / (w * R[:, 2]).sum()
if __name__ == "__main__":
    rng = np.random.default_rng(0); rows = []; keep = {}
    for g, F in FR.items():
        P = prep(F); r = dict(group=g, pairs=len(P))
        for lab, B, gap in (("alternate", 1, False), ("blocks3", 3, False), ("blocks5gap", 5, True)):
            R = stats(P, B, gap); keep[(g, lab)] = R
            if len(R) < 4: continue
            bs = [ratio(R[q]) for q in rng.integers(0, len(R), (1000, len(R)))]; r.update({lab: ratio(R), lab + "_lo": np.percentile(bs, 2.5), lab + "_hi": np.percentile(bs, 97.5), lab + "_pairs": len(R)})
        rows.append(r); print({a: (round(b, 3) if isinstance(b, float) else b) for a, b in r.items()}, flush=True)
    D = pd.DataFrame(rows); D.to_csv("tables/noise_free_share.csv", index=False); out = []
    for lab in ("alternate", "blocks3", "blocks5gap"):
        # one common share over groups, errors in BOTH numerator and denominator: minimise sum over groups of (N - phi T)^2 / Var(N - phi T); interval by the rise of this sum, widened by the misfit between groups
        M = []
        for (g, l), R in keep.items():
            if l != lab or len(R) < 4: continue
            w = R[:, 3] / R[:, 3].sum(); e = lambda q: np.array([(R[q, 3] * R[q, 1]).sum(), (R[q, 3] * R[q, 2]).sum()]) / R[q, 3].sum(); B = np.array([e(q) for q in rng.integers(0, len(R), (2000, len(R)))]); M.append((g, e(np.arange(len(R))), np.cov(B.T)))
        obj = lambda f, skip=None: sum((m[0] - f * m[1]) ** 2 / (V[0, 0] - 2 * f * V[0, 1] + f * f * V[1, 1]) for g, m, V in M if g != skip); gr = np.linspace(-.5, 1.5, 2001); o = np.array([obj(f) for f in gr]); k = o.argmin(); sc = max(1, o[k] / (len(M) - 1)); ok = gr[o <= o[k] + 3.84 * sc]; lo1 = [gr[np.argmin([obj(f, g) for f in gr])] for g, _, _ in M]; out.append(dict(design=lab, groups=len(M), share=gr[k], lo=ok.min(), hi=ok.max(), misfit=o[k], df=len(M) - 1, leave_one_min=min(lo1), leave_one_max=max(lo1))); print({a: (round(float(b), 3) if not isinstance(b, str) else b) for a, b in out[-1].items()}, flush=True)
    pd.DataFrame(out).to_csv("tables/noise_free_share_pooled.csv", index=False)
    # the factor f on the assumed sampling variances: estimated by likelihood, and measured by a block jackknife
    rows = []; prof = np.zeros(21); fs = np.linspace(.5, 2.5, 21)
    for g, F in FR.items():
        P = C.comp(F); fit = lambda f: min((so.minimize(C.nll, s0, args=([(x, v * f, s) for x, v, s in P],), method="Nelder-Mead", options=dict(maxiter=600)) for s0 in ([-2, -2], [-4, -1], [-1, -4])), key=lambda r: r.fun); R = [fit(f) for f in fs]; nl = np.array([r.fun for r in R]); prof += nl - nl.min(); ok = fs[nl <= nl.min() + 1.92]; sh = lambda r: np.exp(r.x[0]) / np.exp(r.x).sum(); ra = []
        for k, s, L in prep(F):
            for y, l, x in L:
                n = len(y)
                if n < 25: continue
                b0, sxx = sl(y, l, x); M_ = np.c_[np.ones(n), l - l.mean(), x - x.mean()]; e = y - M_ @ np.linalg.lstsq(M_, y, rcond=None)[0]; v0 = (e @ e) / (n - 3) * sxx; J = np.array([sl(np.delete(y, q), np.delete(l, q), np.delete(x, q))[0] for q in np.array_split(np.arange(n), n // 5)]); m = len(J); ra.append((m - 1) / m * np.sum((J - J.mean()) ** 2) / v0)
        fj = np.mean(ra) if len(ra) > 5 else np.nan; r = dict(group=g, f_best=fs[nl.argmin()], f_lo=ok.min(), f_hi=ok.max(), jackknife_factor=fj, chromosomes=len(ra), share_f1=sh(fit(1.)), share_best=sh(R[nl.argmin()]), share_jackknife=sh(fit(fj)) if np.isfinite(fj) else np.nan); rows.append(r); print({a: (round(float(b), 3) if not isinstance(b, str) else b) for a, b in r.items()}, flush=True)
    pd.DataFrame(rows).to_csv("tables/noise_factor.csv", index=False); ok = fs[prof <= prof.min() + 1.92]; print("common factor over all groups %.2f (%.2f to %.2f)" % (fs[prof.argmin()], ok.min(), ok.max())); pd.DataFrame(dict(f=fs, rise=prof - prof.min())).to_csv("tables/noise_factor_profile.csv", index=False)
