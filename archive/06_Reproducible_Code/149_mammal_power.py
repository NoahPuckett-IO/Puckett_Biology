"""149_mammal_power.py -- power of the frozen mammal alignment test (FROZEN_PLAN_MAMMAL_ALIGNMENTS.md) before any mammal is downloaded. Shifts simulated from a one-factor model: within a pair, chromosome shift = sqrt(r_p) F + sqrt(1 - r_p) e, r_p heavy-tailed across pairs (as in 145) with mean rho; tested with 50_shift.test (sign flips, one-sided), 2,000 flips, 400 simulations per cell. rho = 0.049 is the bird loss value, 0.085 the bird end-window value, 0.15 near the dense-map value between species, 0 the null (false-positive rate). With an argument: 22 chromosomes."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); S = importlib.import_module("50_shift"); rng = np.random.default_rng(2026); rows = []
import sys
GRID = [(r, p, c) for r in (0., .025, .049, .085) for p in (10, 14, 20) for c in (14,)] if len(sys.argv) < 2 else [(r, p, 22) for r in (0., .049, .085, .15) for p in (14, 18)]
for rho, pairs, chrom in GRID:
    if True:
        if True:
            hits = 0
            for _ in range(400):
                t = rng.standard_t(3, pairs); t = t / np.sqrt(np.mean(t ** 2)); r_ = np.clip(rho * t ** 2, 0, .95)
                B = pd.DataFrame([dict(pair=p, chrom=c, d=np.sqrt(r) * f + np.sqrt(1 - r) * rng.standard_normal()) for p, (r, f) in enumerate(zip(r_, rng.standard_normal(pairs))) for c in range(chrom)])
                hits += S.test(B, B=500, seed=int(rng.integers(1e9)))["p"] < .05
            rows.append(dict(rho=rho, pairs=pairs, chromosomes=chrom, power=hits / 400)); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("tables/mammal_power.csv" if len(sys.argv) < 2 else "tables/mammal_power_22.csv", index=False)
