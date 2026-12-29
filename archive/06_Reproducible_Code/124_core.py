"""124_core.py -- the two functions of 124_inheritance_beyond_size.py as a module: leave-one-out Brownian kriging weights, and removal of covariates by phylogenetic regression."""
import numpy as np, scipy.optimize as so
def loo(V, y):
    n = len(y); o = np.ones(n)
    def f(h): c = np.linalg.cholesky(h * V + (1 - h + 1e-10) * np.eye(n)); a = np.linalg.solve(c, np.c_[y, o]); r = a[:, 0] - a[:, 1] * (a[:, 1] @ a[:, 0]) / (a[:, 1] @ a[:, 1]); return .5 * n * np.log(r @ r) + np.log(np.diag(c)).sum()
    h = so.minimize_scalar(f, bounds=(.02, .98), method="bounded").x; K = np.zeros((n, n))
    for i in range(n): j = np.arange(n) != i; I = np.linalg.inv(h * V[np.ix_(j, j)] + (1 - h) * np.eye(n - 1)); w = I.sum(0) / I.sum(); k = h * V[i, j] @ I; K[i, j] = k + (1 - k.sum()) * w
    return K, h
def gls(y, X, V):
    X = np.c_[np.ones(len(y)), np.asarray(X).reshape(len(y), -1)]; X[:, 1:] = (X[:, 1:] - X[:, 1:].mean(0)) / X[:, 1:].std(0).clip(1e-9); C = np.linalg.inv(.7 * V + .3 * np.eye(len(y))); b = np.linalg.solve(X.T @ C @ X, X.T @ C @ y); r = y - X[:, 1:] @ b[1:]; return r - r.mean()
