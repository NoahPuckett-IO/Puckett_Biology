# Addendum to the bird alignment outcome (21 December 2026)

The outcome file is left as written. Three of its readings have changed:

1. **Why the net control failed.** The outcome blamed the rat pair's unknown bases. That is withdrawn. Mouse (Mm10/Mm39) drives the failure: 0.425, P 0.025. Rat gives −0.087 and dog 0.079. Mouse's median absolute net per window is exactly 0, so its normalised shifts rest on a handful of windows (`153`; first found by the third audit).
2. **W2 strength.** The frozen P = 0.0057 assumes a null centred on zero. A constant difference in loss rate between the two species of a pair, passed through the 500-base pseudocount and position-dependent totals, moves that centre. Against permutation nulls that keep each pair's totals, noise and rate difference (`155`), W2 gives P 0.033 (3 strata), 0.035 (5) and 0.073 (10). Without the pseudocount: 0.037, P 0.088. **Marginal.**
3. **"Survives contiguity" (0.067, P 0.0001).** The per-pair adjustment raises the statistic for any covariate. Calibrated (`158`), contiguity explains no more than random covariates. The conclusion stands, the number does not.

W4 (inheritance) is unchanged under a refitted-h permutation: r 0.576, P 0.001.
