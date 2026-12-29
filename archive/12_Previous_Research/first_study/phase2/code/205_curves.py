"""205_curves.py -- theory curves for four mixes of divergence, closed-form check, and the binned AVONET curve."""
import os, sys; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, H)
import numpy as np, pandas as pd, p2lib as L
from scipy.optimize import minimize
T = H + "/../tables/"; rng = np.random.default_rng(3)
def EV(u, f): V = f(400000); l = -.5 * np.log(V) - .5 * u * u / V; w = np.exp(l - l.max()); return (w * V).sum() / w.sum()
D = {"equal divergence": lambda n: np.ones(n), "exponential": lambda n: rng.exponential(1, n), "gamma, shape 2": lambda n: rng.gamma(2, .5, n), "heavy tail": lambda n: .5 / rng.gamma(1.5, 1, n)}
us = np.geomspace(.03, 4, 25); c = pd.DataFrame({k: [EV(u, f) for u in us] for k, f in D.items()}, index=us); c.to_csv(T + "theory_curves.csv"); print("max error against |u|/sqrt(2)+1/2:", np.abs(c["exponential"] - (us / 2 ** .5 + .5)).max())
q = pd.read_csv(T + "x1_pairs.csv"); v, w = L.npmle(q.U); Z = L.post_V(q.U, v, w); y = q.s2.values; s = Z.mean(); m = lambda t: np.exp(t[0]) + np.exp(t[1]) * Z / s; t = minimize(lambda t: np.mean(np.log(m(t)) + y / y.mean() / m(t)), [-.7, -.7], method="Nelder-Mead").x
q["theory"] = y.mean() * m(t); q["bin"] = pd.qcut(q.U.abs(), 12); q.groupby("bin", observed=True).agg(u=("U", lambda x: x.abs().median()), s2=("s2", "mean"), se=("s2", "sem"), theory=("theory", "mean")).to_csv(T + "x1_curve.csv")
