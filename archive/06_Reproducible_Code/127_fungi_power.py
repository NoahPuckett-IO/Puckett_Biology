"""127_fungi_power.py -- run BEFORE the fungal tests were opened. Power of U1 (sign-flip test) on the fungal design: shifts are simulated with the real numbers of chromosomes and real sampling variances; no observed shift is used or printed. Shared part 0.39 of the true shift (or 0), total true variance as in insects (0.30 per unit of regional variance) or plants (2.1)."""
import sys, importlib, glob, numpy as np, pandas as pd, pairwise as Pw, vert, warnings; warnings.filterwarnings("ignore"); C = importlib.import_module("116_components"); S = C.S; M85 = C.M85; G = S.G; sc = pd.read_csv(G.R0 + "/data/species.csv", low_memory=False).drop_duplicates("taxid"); lin = {int(t): str(l).split(";") for t, l in zip(sc.taxid, sc.lineage)}; X = {t: d for t, d in vert.load_genes("inputs/genes_fungi/fungi_all.tsv.gz").items() if t in lin and len(d) >= 100}; pr = Pw.taxonomy_pairs({t: lin[t] for t in X}); p = pd.concat([d.rename(columns={"acc": "chrom"})[["chrom", "mid"]].reset_index().rename(columns={"sym": "gene"}).assign(species=t) for t, d in X.items()]); F = Pw.frames(p, [(a, b, np.nan) for a, b, _ in pr]); P = [(v, s) for _, v, s in C.comp(F)]; print("pairs", len(P), "chromosomes", sum(len(v) for v, _ in P)); rng = np.random.default_rng(0); rows = []
AFTER = len(sys.argv) > 1  # "after": the total variance found in fungi once the test was open, 0.10
for tot in ((.10,) if AFTER else (.30, 2.1)):
    for phi in (0., .39):
        k = []
        for b in range(200):
            D = []
            for i, (v, s) in enumerate(P): x = rng.standard_normal() * np.sqrt(phi * tot * s) + rng.standard_normal(len(v)) * np.sqrt((1 - phi) * tot * s + v); z = x / np.sqrt(v + np.median(v) * .1 + (1.4826 * np.median(np.abs(x))) ** 2); D.append(pd.DataFrame(dict(pair=i, chrom=range(len(v)), d=z)))
            k.append(S.test(pd.concat(D), B=500, seed=b)["p"] < .05)
        rows.append(dict(total=tot, shared_share=phi, passes=np.mean(k))); print(rows[-1], flush=True)
pd.DataFrame(rows).to_csv("tables/fungi_power_after.csv" if AFTER else "tables/fungi_power.csv", index=False)
