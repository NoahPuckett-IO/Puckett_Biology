"""63_theorem_independent.py -- second, independent check of 04_Mathematical_Theory/THEOREMS.md, by routes not used before: (i) closed form at p = 2; (ii) for p = 1 to 1.75 build the mixing law by numerical Laplace inversion (fixed Talbot contour), check it is non-negative, DRAW from it, and regress V on |U| by Monte Carlo in d = 1 and d = 3; (iii) p = 2.5 and 3: show the signed inverse or the lost mass; (iv) Theorem 4 with d-dimensional shared change, B ~ Beta(d/2, nu/2)."""
import numpy as np, pandas as pd, scipy.stats as st; rows = []; a, c = .3, .7
gx, gw = np.polynomial.legendre.leggauss(400); gx = (gx + 1) / 2; gw = gw / 2
def Hf(x, p):
    """H(x) = exp(-1/2 int_0^x ds/(a + c s^(p/2))) for complex x off the negative axis: s = x y^4, Gauss-Legendre in y"""
    x = np.asarray(x, complex); s = x[..., None] * gx ** 4; return np.exp(-.5 * x * np.sum(gw * 4 * gx ** 3 / (a + c * s ** (p / 2)), axis=-1))
def talbot(F, t, M=28):
    """inverse Laplace transform by the fixed Talbot contour (Abate and Valko 2004)"""
    r = 2 * M / (5 * t); th = np.arange(1, M) * np.pi / M; cot = 1 / np.tan(th); s = r * th * (cot + 1j); sg = th + (th * cot - 1) * cot; return r / M * (.5 * np.exp(r * t) * F(np.array(r + 0j)).real + np.sum((np.exp(t * s) * F(s) * (1 + 1j * sg)).real))
h = 1e-5; y = np.linspace(.05, 8, 400); H2 = lambda v: (1 + c * v ** 2 / a) ** (-1 / (2 * c)); print("p = 2 closed form: max relative error of -uH/H' against a + c u^2: %.1e" % np.max(np.abs(-y * H2(y) / ((H2(y + h) - H2(y - h)) / 2 / h) / (a + c * y ** 2) - 1)), "| quadrature against closed form %.1e" % np.max(np.abs(Hf(y ** 2, 2).real / H2(y) - 1)))
rng = np.random.default_rng(3)
for p in (1, 1.25, 1.5, 1.75):      # below p = 1 double-precision inversion is unstable near 0; those cases rest on the proof and on 14_theorem_checks.py
    lam = np.geomspace(2e-3, 300, 500); q = np.array([talbot(lambda x: Hf(x, p), l) for l in lam]); print("p", p, "grid points without a finite value:", int((~np.isfinite(q)).sum()), "largest lambda there", lam[~np.isfinite(q)].max() if (~np.isfinite(q)).any() else None); q = np.nan_to_num(q, nan=0., posinf=0., neginf=0.); neg = q.min() / q.max(); Q = np.r_[0, np.cumsum((q[1:] + q[:-1]) / 2 * np.diff(lam))]; mass = Q[-1]; L = np.interp(rng.random(1_500_000) * mass, Q, lam); V = 1 / (2 * L)
    for d in (1, 3):
        w = V ** (d / 2 - 1)                                       # dG is proportional to v^(d/2-1) dQ in dimension d
        U = np.sqrt(V) * np.sqrt(rng.chisquare(d, V.size)); b = np.geomspace(.1, 6, 16); k = np.digitize(U, b); err = []
        for j in range(1, 16):
            s = k == j; W_ = w[s]
            if s.sum() > 2000: err.append(np.sum(W_ * V[s]) / np.sum(W_) / (np.sum(W_ * (float(a) + float(c) * U[s] ** p)) / np.sum(W_)) - 1)
        rows.append(dict(p=p, d=d, mass=mass, min_density_rel=neg, median_error=np.median(err), max_abs_error=np.max(np.abs(err)), bins=len(err))); print(rows[-1], flush=True)
for p in (2.5, 3): print("p =", p, ": H(infinity) =", "%.4g" % Hf(np.array(1e14), p).real, "> 0, so mass sits at infinite variance: not attainable")
for d, nu in ((1, 6), (2, 6), (5, 11)):
    V = np.exp(rng.normal(0, 1.5, 100000)); X = V * rng.chisquare(d, V.size); Y = V * rng.chisquare(nu, V.size); B = X / (X + Y); r = st.spearmanr(B, X + Y); print("d", d, "nu", nu, "KS p %.2f; B vs T rho %.4f p %.2f" % (st.kstest(B, st.beta(d / 2, nu / 2).cdf).pvalue, *r)); rows.append(dict(p=np.nan, d=d, nu=nu, ks=st.kstest(B, st.beta(d / 2, nu / 2).cdf).pvalue, rho=r[0]))
pd.DataFrame(rows).to_csv("tables/theorem_independent.csv", index=False)
