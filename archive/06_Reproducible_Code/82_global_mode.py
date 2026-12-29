"""82_global_mode.py -- EXPLORATORY. How much of regional size change is shared genome-wide, when no assumption is made that position matters?
Z: species pairs x regions, log length ratio, pair median removed (overall growth), divided by the pair's robust spread, clipped at 4. Regions are grouped into ancestral chromosomes (Merian elements, or clusters of regions that share a chromosome in most species); chromosomes are split at random into halves A and B.
Learn patterns from half of the species pairs (leading singular pairs of Z_A' Z_B), then in the OTHER pairs score each pair on A and predict B. Share of variance predicted in B, held-out pairs and held-out chromosomes. Null: the same after flipping signs of whole chromosomes in each pair.
Compare with prediction from position and length alone. Then ask what the learned pattern looks like: position, region length, region variability (its spread over pairs), chromosome size."""
import sys, importlib, numpy as np, pandas as pd, scipy.stats as st, warnings; warnings.filterwarnings("ignore"); S = importlib.import_module("50_shift"); G = S.G; C6 = S.C6; rows = []; LOAD = []
def alg(K):
    """label regions by shared chromosome in most species (single linkage at 50%)"""
    n = K.shape[1]; codes = np.full(K.shape, -1); 
    for i in range(len(K)):
        ok = pd.notna(K[i]); codes[i, ok] = pd.factorize(K[i][ok].astype(str))[0]
    lab = -np.ones(n, int); c = 0
    for j in range(n):
        if lab[j] >= 0: continue
        st_ = [j]; lab[j] = c
        while st_:
            q = st_.pop(); ok = (codes >= 0) & (codes[:, [q]] >= 0); eq = ok & (codes == codes[:, [q]]); f = eq.sum(0) / np.maximum(ok.sum(0), 1)
            for r in np.flatnonzero((f > .5) & (ok.sum(0) >= 5) & (lab < 0)): lab[r] = c; st_.append(r)
        c += 1
    return lab
def prep(g):
    W, p, ch = C6.load(g); W = W[W.notna().mean(axis=1) > .5]; T = S.TREES[g.replace("_new", "")](); pr = S.disjoint_pairs(T, list(W.index)); pos, L, K = S.layout(W, p); ix = {s: i for i, s in enumerate(W.index)}; lw = np.log(W.values); I = np.array([ix[a] for a, _, _ in pr]); J = np.array([ix[b] for _, b, _ in pr]); Z = lw[J] - lw[I]; ok = np.isfinite(Z).mean(0) >= .4; Z = Z[:, ok]; Z = Z - np.nanmedian(Z, axis=1, keepdims=True); raw = np.nanstd(np.clip(Z, *np.nanpercentile(Z, [1, 99])), axis=0); Z = Z / (1.4826 * np.nanmedian(np.abs(Z), axis=1, keepdims=True) + 1e-9); Z = np.clip(Z, -4, 4); lab = alg(K[:, ok])
    feat = pd.DataFrame(dict(endness=1 - 2 * np.nanmean(pos[:, ok].astype(float), axis=0), length=np.nanmean(lw[:, ok], axis=0), variability=np.log(raw), chrom=lab)); feat["chromsize"] = feat.groupby("chrom").length.transform("size"); return Z, lab, feat, [t for _, _, t in pr]
def fit_eval(Z, lab, feat, rng, r=1, flip=False):
    n = len(Z); Y = np.nan_to_num(Z); O = np.isfinite(Z).astype(float); u = np.unique(lab)
    if flip: s = rng.choice([-1, 1], (n, len(u))); Y = Y * s[:, np.searchsorted(u, lab)]
    h = rng.permutation(u); sz = pd.Series(lab).value_counts(); A, tot = [], 0
    for c in h:
        if tot < len(lab) / 2: A.append(c); tot += sz[c]
    a = np.isin(lab, A); b = ~a; q = rng.permutation(n); tr, te = q[: n // 2], q[n // 2:]; a_i, b_i = np.flatnonzero(a), np.flatnonzero(b)
    # leading singular vectors of Ya' Yb through the small n x n problem
    Ka, Kb = Y[tr][:, a_i] @ Y[tr][:, a_i].T, Y[tr][:, b_i] @ Y[tr][:, b_i].T; ua, sa, _ = np.linalg.svd(Ka); ub, sb, _ = np.linalg.svd(Kb); sa = np.sqrt(np.maximum(sa, 0)); sb = np.sqrt(np.maximum(sb, 0)); m = (sa[:, None] * (ua.T @ ub)) * sb[None]; P_, d, Q_ = np.linalg.svd(m); out = []
    def r2(la, lb):       # scores from A in test pairs; scale learned in training pairs
        sc = lambda idx: (Y[idx][:, a_i] @ la) / np.sqrt((O[idx][:, a_i] @ la ** 2) + 1e-9); x, xt = sc(tr), sc(te); D = np.linalg.lstsq(np.concatenate([(x[:, [k]] * lb[:, k][None]).ravel()[:, None] for k in range(la.shape[1])], 1) * O[tr][:, b_i].ravel()[:, None], Y[tr][:, b_i].ravel(), rcond=None)[0]; pred = (xt * D) @ lb.T * O[te][:, b_i]; return 1 - np.sum((Y[te][:, b_i] - pred) ** 2) / np.sum(Y[te][:, b_i] ** 2)
    va = Y[tr][:, a_i].T @ (ua / np.maximum(sa, 1e-9)) @ P_[:, :r]; vb = Y[tr][:, b_i].T @ (ub / np.maximum(sb, 1e-9)) @ Q_[:r].T; learned = r2(va, vb)
    f = np.c_[feat.endness, feat.length]; f = (f - f.mean(0)) / f.std(0); known = r2(f[a_i], f[b_i]); return learned, known
for g in sys.argv[1:] or ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new"]:
    Z, lab, feat, t = prep(g); rng = np.random.default_rng(0); n = len(Z); res = np.array([fit_eval(Z, lab, feat, rng) for _ in range(60)]); r2_ = np.array([fit_eval(Z, lab, feat, rng, r=2)[0] for _ in range(60)]); nul = np.array([fit_eval(Z, lab, feat, rng, flip=True) for _ in range(60)])
    # pattern from all data: leading eigenvector of the between-chromosome part of Z'Z, by power iteration
    Y = np.nan_to_num(Z); u = np.unique(lab); M = [np.flatnonzero(lab == c) for c in u]; v = np.random.default_rng(1).normal(size=Y.shape[1]); hist = []
    for _ in range(300):
        x = Y @ v; w = Y.T @ x
        for i in M: w[i] -= Y[:, i].T @ (Y[:, i] @ v[i])
        w += 0.0 * v; nv = np.linalg.norm(w); v = w / nv
    x = Y @ v; F = feat.assign(loading=v * np.sign(np.sum(v * (feat.endness - feat.endness.mean())) or 1)); LOAD.append(F.assign(group=g)); c = lambda k: st.spearmanr(F[k], F.loading)[0]; X_ = F[["endness", "length", "variability", "chromsize"]].rank(); X_ = (X_ - X_.mean()) / X_.std(); ll = F.loading.rank(); ll = (ll - ll.mean()) / ll.std(); beta = np.linalg.lstsq(X_.values, ll.values, rcond=None)[0]; R2 = 1 - np.sum((ll - X_.values @ beta) ** 2) / np.sum(ll ** 2); samesign = max((F.loading > 0).mean(), (F.loading < 0).mean())
    rows.append(dict(group=g, pairs=n, regions=Z.shape[1], chromosomes=len(u), learned=res[:, 0].mean(), learned2=r2_.mean(), position_length=res[:, 1].mean(), null_learned=nul[:, 0].mean(), null_hi=np.percentile(nul[:, 0], 95), null_pl=nul[:, 1].mean(), null_pl_hi=np.percentile(nul[:, 1], 95), r_endness=c("endness"), r_length=c("length"), r_variability=c("variability"), r_chromsize=c("chromsize"), b_endness=beta[0], b_length=beta[1], b_variability=beta[2], b_chromsize=beta[3], loading_R2=R2, same_sign=samesign)); print({a: round(b, 4) if isinstance(b, float) else b for a, b in rows[-1].items()}, flush=True)
pd.DataFrame(rows).to_csv("tables/global_mode.csv", index=False); pd.concat(LOAD).to_csv("tables/global_mode_loadings.csv", index=False)
