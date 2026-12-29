"""Recompute the correlations of finding 2 from species-level tables. Python 3 standard library only.

    python findings/02-Inherited-Placement/verify.py

1. One genome, one number: the index from one half of a species' chromosomes against the other half.
2. The frozen test: the index of each species, against the prediction made from relatives in a data set that shares
   no species, gene or chromosome with it. Average correlation over 40 random splits of the chromosomes.
The stored splits come from a second run (135_cross_set_detail.py), so r differs a little from the frozen values
(0.74, 0.67, 0.60). The first half-genome split is likewise one draw of several.
The predictions themselves need the species trees; archive/06_Reproducible_Code/119_cross_set_strict.py makes them.
"""
import csv, gzip, math, pathlib
TABLES = pathlib.Path(__file__).resolve().parents[2] / "archive/06_Reproducible_Code/tables"


def corr(x, y):
    mx, my = sum(x) / len(x), sum(y) / len(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    return sxy / math.sqrt(sum((a - mx) ** 2 for a in x) * sum((b - my) ** 2 for b in y))


def group(rows, *keys):
    out = {}
    for r in rows:
        out.setdefault(tuple(r[k] for k in keys), []).append(r)
    return out


def main():
    print("Half of the chromosomes against the other half (one random split)")
    with open(TABLES / "figF_halves.csv") as f:
        rows = [r for r in csv.DictReader(f) if r["half1"] and r["half2"]]
    for (g,), v in group(rows, "group").items():
        print(f"  {g:12s} {len(v):4d} species  r = {corr([float(r['half1']) for r in v], [float(r['half2']) for r in v]):.2f}")
    print("Prediction from relatives in another data set (frozen test)")
    with gzip.open(TABLES / "cross_set_strict_splits.csv.gz", "rt") as f:
        splits = group(csv.DictReader(f), "group", "split")
    for g in ("fishes", "birds", "mammals"):
        r = [corr([float(x["predicted"]) for x in v], [float(x["observed"]) for x in v])
             for (name, _), v in splits.items() if name == g]
        print(f"  {g:12s} {len(r):4d} splits   r = {sum(r) / len(r):.2f}")


if __name__ == "__main__":
    main()
