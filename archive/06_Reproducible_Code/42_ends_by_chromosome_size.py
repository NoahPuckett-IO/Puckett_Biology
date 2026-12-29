"""42_ends_by_chromosome_size.py -- EXPLORATORY: is the ends pattern hidden in birds by their tiny chromosomes? Repeats 16_ends.py keeping only regions on large, or only on small, chromosomes."""
import os, sys, pandas as pd, numpy as np, contextlib, io, warnings; warnings.filterwarnings("ignore"); rows = []
src = open(os.path.dirname(os.path.abspath(__file__)) + "/16_ends.py").read()
for a, minp in (("birds", 20), ("birds_new", 20), ("squamates", 12), ("mammals", 20), ("mammals_new", 20), ("fishes_new", 20)):
    for part in ("large", "small"):
        os.environ["MINP"] = str(minp); sys.argv = ["x", "lepidoptera:1"]; import importlib, regions as G; sys.modules.pop("06_coherence", None)
        s = src.replace('; rows = []; rng', '; _l = C6.load\ndef _f(g):\n    W, p, ch = _l(A0); q = p[p.species.isin(W.index)]; e = q.groupby(["species", "chrom"]).mid.max().rename("L"); z = q.join(e, on=["species", "chrom"]); gl = e.groupby("species").sum(); z["f"] = z.L / gl.reindex(z.species).values; f = z.groupby("gene").f.median(); t = [f.get(c.split("|")[0], 0) for c in W.columns]; cut = np.median(t); return W.loc[:, (np.array(t) >= cut) == (PART == "large")], p, ch\nC6.load = _f; rows = []; rng', 1)
        s = s[:s.index("pd.DataFrame(rows).to_csv")]; ns = dict(A0=a, PART=part, __name__="y")
        with contextlib.redirect_stdout(io.StringIO()): exec(s, ns)
        r = [x for x in ns["rows"] if x["removed"] == "nothing"][0]; rows.append(dict(r, group=a, chromosomes=part)); print(a, part, "ends", int(r["end_regions"]), "contrast %.3f (%.3f to %.3f)" % (r["contrast"], r["lo"], r["hi"]), flush=True)
pd.DataFrame(rows).to_csv("tables/ends_by_chromosome_size.csv", index=False)
