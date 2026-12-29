"""Recompute finding 1 from the shift of every chromosome. Python 3 standard library only.

    python findings/01-Shared-Shift/verify.py

Input: archive/06_Reproducible_Code/tables/precise_<set>.csv, one row per chromosome of each species pair.
  pos = shift of the chromosome: slope of log length ratio on closeness to the end, region length held constant
  d   = pos divided by sqrt(its sampling variance + the spread of shifts within the pair)
Prints, for each set, how often two chromosomes of one pair shift the same way, and the coordination statistic.
P comes from giving every chromosome a random sign, which is what "chromosomes are independent" would mean.
The four sets of new lineages (sharks, reptiles, amphibians 3, invertebrates) have no such table in the archive;
recheck.sh covers sharks, reptiles and amphibians from raw gene positions.
"""
import csv, math, pathlib, random
TABLES = pathlib.Path(__file__).resolve().parents[2] / "archive/06_Reproducible_Code/tables"
SETS = ["lep", "fishes", "fishes_new", "birds", "birds_new", "mammals", "mammals_new",
        "squamates", "amphibians", "insects", "plants"]
FLIPS = 2000


def load(name):
    """{pair: [d, d, ...]} for pairs with at least four chromosomes"""
    pairs = {}
    with open(TABLES / f"precise_{name}.csv") as f:
        for r in csv.DictReader(f):
            pairs.setdefault(r["pair"], []).append(float(r["d"]))
    return [v for v in pairs.values() if len(v) >= 4]


def same_direction(pairs):
    """share of chromosome pairs with the same sign, each species pair counted once"""
    out = []
    for v in pairs:
        n, k = len(v), sum(x > 0 for x in v)
        out.append(1 - 2 * k * (n - k) / (n * (n - 1)))
    return sum(out) / len(out)


def scale(v):
    r = math.sqrt(sum(x * x for x in v) / len(v))
    return [x / r for x in v]


def coordination(pairs):
    """mean product of shifts of different chromosomes of one species pair; 0 if independent"""
    num = sum((sum(v) ** 2 - sum(x * x for x in v)) / (len(v) - 1) for v in pairs)
    return num / sum(len(v) for v in pairs)


def main():
    rng = random.Random(1)
    print(f"{'set':12s} {'pairs':>5s} {'same way':>9s} {'coordination':>13s} {'P':>8s}")
    for name in SETS:
        pairs = [scale(v) for v in load(name)]
        seen = coordination(pairs)
        hits = sum(coordination([[x if rng.random() < .5 else -x for x in v] for v in pairs]) >= seen
                   for _ in range(FLIPS))
        print(f"{name:12s} {len(pairs):5d} {same_direction(pairs):9.3f} {seen:13.3f} {(hits + 1) / (FLIPS + 1):8.4f}")


if __name__ == "__main__":
    main()
