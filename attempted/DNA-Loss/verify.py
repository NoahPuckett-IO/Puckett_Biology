"""Recompute the loss and net-length tests on genome alignments. Python 3 standard library only.

    python attempted/DNA-Loss/verify.py

Input: window tables in archive/06_Reproducible_Code/tables, five 1-Mb windows per chromosome (u = 0, 1/4, 1/2, 3/4, 1).
Shift of a chromosome = slope of the window value on closeness to the end, limited to 3 robust SDs within the pair.
Steps and thresholds follow 132_nets_test.py, the script that was hashed before the mammal data were downloaded.
"""
import csv, gzip, math, pathlib, random, statistics as st
TABLES = pathlib.Path(__file__).resolve().parents[2] / "archive/06_Reproducible_Code/tables"


def shifts(file, col, control):
    win = {}
    with gzip.open(TABLES / file, "rt") as f:
        for r in csv.DictReader(f):
            if (r["control"] == "True") == control:
                win.setdefault((r["pair"], r["a"], r["b"]), {}).setdefault(r["chrom"], []).append((2 * abs(float(r["u"]) - .5), float(r[col])))
    out = {}
    for (_, a, b), chroms in win.items():
        d = []
        for w in chroms.values():
            x, y = zip(*w)
            mx = sum(x) / len(x)
            sxx = sum((v - mx) ** 2 for v in x)
            if len(w) >= 4 and math.sqrt(sxx / len(x)) >= .1:
                d.append(sum((v - mx) * z for v, z in w) / sxx)
        if len(d) >= 8:
            m = 3 * 1.4826 * st.median(abs(v) for v in d)
            d = [max(-m, min(m, v)) for v in d]
            r = math.sqrt(sum(v * v for v in d) / len(d))
            if r > 0:
                out[a + "/" + b] = [v / r for v in d]
    return out


def coordination(pairs):
    return sum((sum(v) ** 2 - sum(x * x for x in v)) / (len(v) - 1) for v in pairs) / sum(map(len, pairs))


def p_value(pairs, seen, rng, B=2000):
    return (1 + sum(coordination([[x if rng.random() < .5 else -x for x in v] for v in pairs]) >= seen for _ in range(B))) / (B + 1)


def main():
    rng = random.Random(1)
    for name, file in (("birds", "nets_pair_windows.csv.gz"), ("mammals", "mammal_pair_windows.csv.gz")):
        for col in ("loss", "net"):
            for control in (False, True):
                s = shifts(file, col, control)
                v = coordination(s.values())
                print(f"{name:8s} {col:4s} {'same species' if control else 'species pairs':13s} {len(s):3d} pairs  {v:7.3f}  P = {p_value(list(s.values()), v, rng):.4f}")
        s = shifts(file, "loss", False)
        if name == "mammals":
            k = max(s, key=lambda k: -coordination([v for j, v in s.items() if j != k]))
            print(f"mammals  loss without {k}: {coordination([v for j, v in s.items() if j != k]):.3f}")
    print("These are raw P values. The three primary mammal tests fail once corrected as planned (0.065).")


if __name__ == "__main__":
    main()
