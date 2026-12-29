"""148_terminal_or_gradient.py -- EXPLORATORY, after 146-147 showed that in bird alignments the shared shift lives in the terminal 1-Mb window. Is that true of every group with gene-to-gene regions, or only birds?
u = distance of a region from the nearer chromosome end, as a share of chromosome length (0 to 0.5). Agreement across chromosomes (sign flips, 50_shift.test) of the precision-weighted position slope (85_precision.slopes) computed (a) on all regions, (b) without regions within 5% of an end, (c) without 10%, (d) on the outer 25% only."""
import importlib, numpy as np, pandas as pd, warnings; warnings.filterwarnings("ignore"); M85 = importlib.import_module("85_precision"); S = importlib.import_module("50_shift"); C = importlib.import_module("116_components"); FR = {**C.FR, **C.NW}; out = []
for g, F in FR.items():
    for lab, m in (("all", F.u >= 0), ("drop outer 5%", F.u >= .05), ("drop outer 10%", F.u >= .10), ("outer 25% only", F.u < .25)):
        B = M85.slopes(F[m]); B = B[B.groupby("pair").pos.transform("size") >= 4]
        r = S.test(B.rename(columns={"pos": "d", "c": "chrom"})[["pair", "chrom", "d"]], B=4000, seed=1) if len(B) else {}; out.append(dict(group=g, regions=lab, **r)); print(g, lab, {k: round(v, 4) for k, v in r.items()}, flush=True)
pd.DataFrame(out).to_csv("tables/terminal_or_gradient.csv", index=False)
