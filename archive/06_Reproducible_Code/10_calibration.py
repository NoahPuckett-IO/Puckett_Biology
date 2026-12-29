"""10_calibration.py -- does the ratio-total test hold its level for any divergence mix, and has it power? Compared with the exponent rule used in the withdrawn claim."""
import sys, json, numpy as np, pandas as pd, ratiototal as Q; sys.path.insert(0, Q.__file__.rsplit("/", 2)[0] + "/06_Reproducible_Code"); rng = np.random.default_rng(4)
from scipy.optimize import minimize
def expo(U, s2):
    u, y = np.abs(U), s2 / np.median(s2); u = u / np.median(u); f = lambda t: np.mean(np.abs(np.log(np.exp(t[0]) + np.exp(t[1]) * u ** np.exp(t[2])) - np.log(y))) if np.all(np.abs(t) < 12) else 1e9
    return float(np.exp(minimize(f, [-.7, -.7, 0.], method="Nelder-Mead", options=dict(maxiter=300)).x[2]))
G = {"equal": lambda n: np.ones(n), "exponential": lambda n: rng.exponential(1, n), "lognormal, sd 1.5": lambda n: rng.lognormal(0, 1.5, n), "heavy tail": lambda n: 1 / rng.gamma(1.2, 1, n), "two ages": lambda n: rng.choice([.02, 1.], n)}
rows = []
for nu in (5, 25):
    for g, f in G.items():
        for gam in (0, .5):
            if g == "equal" and gam: continue
            p, ex = [], []
            for i in range(300):
                V = f(100); U = rng.normal(size=100) * np.sqrt(V); s = .2 * V ** (1 - gam) * rng.chisquare(nu, 100) / nu; p.append(Q.test(U, s, nu, B=99, rng=rng)["p"])
                if i < 60: ex.append(expo(U, s))
            rows.append(dict(df=nu, divergence=g, gamma=gam, reject=np.mean(np.array(p) <= .05), exponent_median=np.median(ex), exponent_below_1_5=np.mean(np.array(ex) < 1.5))); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("tables/ratio_total_calibration.csv", index=False)
