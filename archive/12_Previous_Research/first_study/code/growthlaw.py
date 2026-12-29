"""growthlaw.py -- fit s2 = a + b |U|^p  (chromosome-specific variance against genome-wide change).
p = 2: specific change is a fixed fraction of growth;  p = 1: specific variance accumulates per unit of net growth;
p = 0: unrelated. Fitted on the log scale with a robust (soft-L1) loss; U^2 is debiased by s2/n."""
import numpy as np
from scipy.optimize import least_squares


def fit(U, s2, p_fixed=None):
    u, y = np.abs(np.asarray(U)), np.log(np.maximum(np.asarray(s2), 1e-7))
    best = None
    for p0 in ((p_fixed,) if p_fixed is not None else (0.5, 1.0, 2.0)):
        x0 = [np.quantile(y, 0.3), np.quantile(y, 0.6)] + ([] if p_fixed is not None else [p0])

        def res(t):
            p = p_fixed if p_fixed is not None else t[2]
            return np.log(np.exp(t[0]) + np.exp(t[1]) * u ** p) - y
        lb, ub = [-16, -16] + ([] if p_fixed is not None else [0.0]), [2, 4] + ([] if p_fixed is not None else [6.0])
        r = least_squares(res, np.clip(x0, lb, ub), bounds=(lb, ub), loss="soft_l1")
        if best is None or r.cost < best.cost:
            best = r
    t = best.x
    return np.exp(t[0]), np.exp(t[1]), (p_fixed if p_fixed is not None else t[2]), best.cost


def boot_p(U, s2, cl, B=400, seed=0):
    U, s2, rng = np.asarray(U), np.asarray(s2), np.random.default_rng(seed)
    u, inv = np.unique(np.asarray(cl).astype(str), return_inverse=True)
    ix = [np.where(inv == k)[0] for k in range(len(u))]
    out = []
    for _ in range(B):
        j = np.concatenate([ix[k] for k in rng.integers(0, len(u), len(u))])
        out.append(fit(U[j], s2[j])[:3])
    return np.percentile(np.array(out), [2.5, 97.5], axis=0)
