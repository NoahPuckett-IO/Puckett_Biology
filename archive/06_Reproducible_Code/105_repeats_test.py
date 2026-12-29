"""105_repeats_test.py -- runs FROZEN_PLAN_REPEATS.md on inputs/repeats_windows.csv."""
import numpy as np, pandas as pd; W = pd.read_csv("inputs/repeats_windows.csv"); d = pd.read_csv("tables/episodic_pairs_named.csv"); d = d[d.post > .8]; rng = np.random.default_rng(20261220); W["end"] = W.u < .2; rows, out = [], []
def R(sp, v): h = W[W.species == sp]; x = -np.log(1 - h[v].clip(upper=.95)); return x[h.end].mean() - x[~h.end].mean()
have = set(W.species); P = d[d.a.isin(have) & d.b.isin(have)].copy()
for v in ("F", "young", "any"): P["dR_" + v] = [R(b, v) - R(a, v) for a, b in zip(P.a, P.b)]
x = .70 * P.m.values; print("pairs", len(P), P.group.value_counts().to_dict())
for lab, v in (("R1, R2 interspersed repeats", "F"), ("R3 young repeats", "young"), ("secondary: all repeats", "any")):
    y = P["dR_" + v].values; c = lambda y, x: np.sum(x * y) / np.sqrt(np.sum(x ** 2) * np.sum(y ** 2)); o = c(y, x); nul = np.array([c(y * rng.choice([-1, 1], len(y)), x) for _ in range(20000)]); i = rng.integers(0, len(y), (10000, len(y))); sl = np.sum(x[i] * y[i], 1) / np.sum(x[i] ** 2, 1); out.append(dict(test=lab, pairs=len(y), r=o, p_one_sided=(1 + np.sum(nul >= o - 1e-12)) / 20001, slope=np.sum(x * y) / np.sum(x * x), lo=np.percentile(sl, 2.5), hi=np.percentile(sl, 97.5), same_sign=int(np.sum(x * y > 0)))); print({a: round(b, 4) if isinstance(b, float) else b for a, b in out[-1].items()})
pd.DataFrame(out).to_csv("tables/repeats_test.csv", index=False); P.to_csv("tables/repeats_pairs.csv", index=False); print(P[["group", "a", "b", "m", "dR_F", "dR_young"]].round(3).to_string())
