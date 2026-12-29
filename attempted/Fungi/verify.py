"""Recompute the failed fungal test from its 17 species pairs. Python 3 standard library only.

    python attempted/Fungi/verify.py

contribution = ((sum of shifts)^2 - sum of squared shifts) / (chromosomes - 1), with shifts scaled to unit size in
the pair. The coordination statistic is the sum of contributions over the number of chromosomes.
"""
import csv, pathlib
T = pathlib.Path(__file__).resolve().parents[2] / "archive/06_Reproducible_Code/tables/fungal_pairs.csv"
rows = list(csv.DictReader(open(T)))
c, n = [float(r["contribution"]) for r in rows], [int(r["chromosomes"]) for r in rows]
print(f"pairs {len(rows)}, chromosomes {sum(n)}")
print(f"coordination {sum(c) / sum(n):.3f}")
print(f"pairs that pull it below zero: {sum(x < 0 for x in c)} of {len(c)}")
loo = [(sum(c) - x) / (sum(n) - k) for x, k in zip(c, n)]
print(f"leaving out one pair at a time: {min(loo):.3f} to {max(loo):.3f}")
