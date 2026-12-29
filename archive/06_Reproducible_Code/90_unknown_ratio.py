"""90_unknown_ratio.py -- numerical check of Proposition 6: for y(u) = a + c|u|^p with 0 <= p <= 2, EVERY ratio rho reproduces the curve exactly. For several rho, build the mixing law by Laplace inversion of exp(-(rho/2) int ds/y), draw V, U and s^2 = rho V chi2/nu, and compare E[s^2 | U] with y. Also the counterexample: two ages (not infinitely divisible) fail for some rho."""
import numpy as np, pandas as pd; src = open("63_theorem_independent.py").read(); exec(src[:src.index("rng = np.random")]); rng = np.random.default_rng(6); out = []
def Hr(x, p, rho):
    """exp(-(rho/2) int_0^x ds/y), with rho inside the exponent (a complex power of exp would change branch)"""
    x = np.asarray(x, complex); s = x[..., None] * gx ** 4; return np.exp(-.5 * rho * x * np.sum(gw * 4 * gx ** 3 / (a + c * s ** (p / 2)), axis=-1))
for p in (1, 1.5):
    for rho in (.4, 1, 3):
        F = lambda x: Hr(x, p, rho); lam = np.geomspace(max(2e-3, .02 * rho ** 2) if p == 1 else 1e-7 * rho ** 4, 600 * max(1, rho), 1500)      # below this the density is negligible and double-precision inversion unstable
        q = np.array([talbot(F, l) for l in lam]); q = np.nan_to_num(q, nan=0., posinf=0., neginf=0.); m0 = np.argmax(np.where(lam > .08 * rho ** 2, q, -1)); bad = [i for i in range(m0 - 1, -1, -1) if q[i] < 0 or q[i] > q[i + 1] * 1.0001]; q[:(bad[0] + 1 if bad else 0)] = 0.; Q = np.r_[0, np.cumsum((q[1:] + q[:-1]) / 2 * np.diff(lam))]; L = np.interp(rng.random(1_500_000) * Q[-1], Q, lam); V = 1 / (2 * L); w = V ** -.5; U = np.sqrt(V) * np.abs(rng.normal(size=V.size)); s2 = rho * V * rng.chisquare(20, V.size) / 20; k = np.digitize(U, np.geomspace(.1, 5, 13)); e = [np.sum((w * s2)[k == j]) / np.sum((w * (a + c * U ** p))[k == j]) - 1 for j in range(1, 13) if (k == j).sum() > 3000]; out.append(dict(p=p, rho=rho, mass=Q[-1], min_density=q.min() / q.max(), median_error=np.median(e), max_error=np.max(np.abs(e)))); print({i: round(float(v), 4) for i, v in out[-1].items()})
# two ages: H = .5 e^-x + .5 e^-5x is attainable at rho = 1; at rho = 1/2, sqrt(H) must fail complete monotonicity
def derivs(f, x, n, h=.12): d = [f(x + h * np.arange(n + 1))]; [d.append(np.diff(d[-1])) for _ in range(n)]; return [float((-1) ** i * d[i][0]) for i in range(n + 1)]
H1 = lambda x: .5 * np.exp(-x) + .5 * np.exp(-5 * x)
for r in (1, .5, 2): m = min(min(derivs(lambda z: H1(z) ** r, x, 12)) for x in np.linspace(0, 3, 61)); print("two ages, rho", r, "smallest signed finite difference %.2e ->" % m, "fails" if m < -1e-12 else "consistent with complete monotonicity"); out.append(dict(p=np.nan, rho=r, min_density=m))
pd.DataFrame(out).to_csv("tables/unknown_ratio.csv", index=False)
