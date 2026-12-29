"""ratiototal.py -- exact-in-the-nuisance test that shared and part-specific change keep a constant ratio.

Pair i: U_i | V_i ~ N(0, V_i); nu * s2_i / (rho V_i) ~ chi2_nu, independent. V_i (divergence x rate) unknown, any distribution.
Fact: T_i = U_i^2 + nu s2_i / rho and B_i = U_i^2 / T_i are independent given V_i, and B_i ~ Beta(1/2, nu/2) whatever V_i is.
So, conditionally on the totals T, the data law is free of the divergence distribution: redraw B, keep T.
"""
import numpy as np, scipy.stats as st
from scipy.optimize import brentq
def rho_hat(U, s2, nu):
    """ratio-scale estimate: solves mean of the probability transform of F = 1/2, so heavy-tailed V is irrelevant"""
    R = U ** 2 / s2; f = lambda l: np.mean(st.f.cdf(R * np.exp(l), 1, nu)) - .5; return np.exp(brentq(f, -40, 40))
def stat(U, s2, nu):
    r = rho_hat(U, s2, nu); T = U ** 2 + nu * s2 / r; z = st.norm.ppf(np.clip(st.f.cdf(U ** 2 / s2 * r, 1, nu), 1e-9, 1 - 1e-9)); return st.spearmanr(z, T)[0], r, T, z
def test(U, s2, nu, B=999, rng=None, extra=None):
    """two-sided test of constant ratio; positive rho_s = larger/older pairs are relatively MORE concerted. extra(U, s2) -> any other statistic to calibrate the same way"""
    rng = rng or np.random.default_rng(0); U, s2 = np.asarray(U, float), np.asarray(s2, float); nu = np.broadcast_to(nu, U.shape).astype(float); o, r, T, z = stat(U, s2, nu); e0 = extra(U, s2) if extra else None; n0, e = [], []
    for _ in range(B):
        b = rng.beta(.5, nu / 2); u, s = np.sqrt(T * b), T * (1 - b) * r / nu; n0.append(stat(u, s, nu)[0])
        if extra: e.append(extra(u, s))
    n0 = np.array(n0); out = dict(n=len(U), assoc=float(o), rho=float(r), p=float((1 + (np.abs(n0 - n0.mean()) >= abs(o - n0.mean())).sum()) / (B + 1)))
    if extra: e = np.array(e); out.update(extra=float(e0), extra_null=[float(q) for q in np.percentile(e, [2.5, 50, 97.5])], extra_p=float(min(1, 2 * (1 + min((e <= e0).sum(), (e >= e0).sum())) / (B + 1))))
    return out
