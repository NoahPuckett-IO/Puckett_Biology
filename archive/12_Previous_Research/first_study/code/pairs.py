"""pairs.py -- species pairs, size-rank matching, its bias correction, and pair-level summaries."""
import numpy as np, pandas as pd

GRID = np.array([0, .01, .02, .03, .045, .06, .08, .1, .13, .16, .2, .25, .3, .4, .5, .7, 1.0])


def rank_bias_curve(x, rng, reps=30):
    """E[variance of rank-matched log ratios] as a function of the true chromosome-specific SD, when the partner
    karyotype is x plus independent noise. On Lepidoptera with known homology this correction returns about 1.5
    times the true specific variance, i.e. it errs towards UNDERstating concertedness."""
    x = np.sort(x - x.mean())
    out = []
    for s in GRID:
        d = np.sort(x + rng.normal(0, s, (reps, len(x))), axis=1) - x
        out.append(d.var(axis=1, ddof=1).mean())
    return np.maximum.accumulate(np.array(out))


def correct(s2r, curve):
    """Invert the curve: rank-matched variance -> variance of true homologues (capped at the grid end)."""
    g2 = GRID ** 2
    if s2r >= curve[-1]:
        return max(s2r, g2[-1])
    i = np.searchsorted(curve, s2r, side="left")
    if i == 0:
        return s2r
    lo, hi = curve[i - 1], curve[i]
    f = 0 if hi == lo else (s2r - lo) / (hi - lo)
    return max(s2r, g2[i - 1] + f * (g2[i] - g2[i - 1]))


def pair_row(la, lb, rng, do_correct=True):
    """la, lb: log lengths of autosomes (equal number). Rank matching."""
    a, b = np.sort(la), np.sort(lb)
    z = b - a
    n = len(z)
    U, s2 = z.mean(), z.var(ddof=1)
    r = dict(n=n, U=U, s2r=s2, sda=a.std(ddof=1), sdb=b.std(ddof=1), gma=a.mean(), gmb=b.mean(),
             Ga=np.log(np.exp(a).sum()), Gb=np.log(np.exp(b).sum()))
    if do_correct:
        r["s2"] = correct(s2, (rank_bias_curve(a, rng) + rank_bias_curve(b, rng)) / 2)
    return r


def C_psi(U, s2, n):
    U, s2, n = map(np.asarray, (U, s2, n))
    u2 = U ** 2 - s2 / n
    return u2.mean() / (u2.mean() + s2.mean()), (U ** 2).mean() / (s2 / n).mean()


def theta(q):
    x = (q.gmb - q.gma).values
    y = np.log(q.sdb / q.sda).values
    return (x @ y) / (x @ x)


def random_pairing(keys, rng):
    """keys: Series index=species id, value=group key. Random disjoint pairs inside each group."""
    out = []
    for _, ix in keys.groupby(keys).groups.items():
        ix = np.array(ix)
        if len(ix) < 2:
            continue
        ix = rng.permutation(ix)
        out += [(ix[i], ix[i + 1]) for i in range(0, len(ix) - 1, 2)]
    return out


def summarise(Q, rng, B=1000, clus=None):
    """Point estimates with a bootstrap over clusters (default: pairs)."""
    s = "s2" if "s2" in Q else "s2r"
    f = lambda q: np.array([*C_psi(q.U, q[s], q.n), theta(q)])
    est = f(Q)
    cl = Q[clus].values if clus else np.arange(len(Q))
    u, inv = np.unique(cl, return_inverse=True)
    idx = [np.where(inv == k)[0] for k in range(len(u))]
    bs = np.array([f(Q.iloc[np.concatenate([idx[k] for k in rng.integers(0, len(u), len(u))])]) for _ in range(B)])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5], axis=0)
    return dict(pairs=len(Q), clusters=len(u), C=est[0], C_lo=lo[0], C_hi=hi[0], Psi=est[1], Psi_lo=lo[1], Psi_hi=hi[1],
                theta=est[2], th_lo=lo[2], th_hi=hi[2], sd_shared=np.sqrt((Q.U ** 2).mean()), sd_spec=np.sqrt(Q[s].mean()))
