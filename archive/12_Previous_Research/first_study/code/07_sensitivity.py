#!/usr/bin/env python3
"""07_sensitivity.py -- global estimates under alternative filters; writes tables/sensitivity.csv"""
import os, sys, importlib
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
g = importlib.import_module("04_global")
wright = set(pd.read_csv(HERE + "/../data/wright2024/prop.tsv", sep="\t").species.str.replace("_", " "))
allsp = lambda s: np.ones(len(s), bool)
CHECKS = [("All species, both halves", allsp, {}),
          ("One pipeline only (Wellcome Sanger)", lambda s: s.submitter.str.lower().str.contains("wellcome sanger"), {}),
          ("Contig N50 >= 1 Mb", allsp, dict(n50=1e6)), ("Placed fraction >= 0.98", allsp, dict(placed=.98)),
          ("n >= 10 autosomes", allsp, dict(min_n=10)), ("No vertebrates or fungi", lambda s: ~s.group.isin(["Vertebrates", "Fungi"]), {}),
          ("Named chromosome count matches NCBI", lambda s: s.n_chr == s.chrom_count, {}),
          ("Lep: species not in Wright 2024", lambda s: (s.group == "Lepidoptera") & ~s.species.isin(wright), {})]
out = []
for lab, f, kw in CHECKS:
    S, X = g.load(None, **kw); S = S[f(S)]; R = g.run(S, g.Pairs(X), "genus", n=60); R.insert(0, "check", lab); out.append(R)
pd.concat(out).to_csv(HERE + "/../tables/sensitivity.csv", index=False)
