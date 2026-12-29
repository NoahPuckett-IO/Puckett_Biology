# Frozen plan: can one set of species predict another, with other genes?

Written 20 December 2026, about 17:42 UTC. The placement index of every species has been computed within its own set. **The two sets have never been compared or combined.** Set 2 has other species and another random draw of genes than set 1; only the method and the tree are shared.

**Prediction.** If placement is an inherited, genome-wide property, the index of a set-2 species can be predicted from its relatives in set 1, although no gene and no species is shared.

**Method.** Index and errors from `112_trait.py`. Species found in both sets are removed from set 2. Brownian motion is fitted to set 1 only (rate, mean, known errors). The conditional mean for each set-2 species is the prediction. Score: Pearson correlation r between predicted and observed index over set-2 species.

**Null.** Close relatives resemble each other, so ordinary permutation is wrong. We simulate 5,000 set-1 traits on the same tree with the fitted rate and errors, unrelated to set 2, predict set 2 from each, and correlate with the observed set-2 index. P = share of simulated r at least as large as the observed one.

| | Class | Passes if |
|---|---|---|
| X1 | Fishes | Holm-corrected P < 0.05 over X1 to X3 |
| X2 | Birds | same |
| X3 | Mammals | same |

Also reported: variance explained after one common rescaling, and coverage of 95% prediction intervals.

**What would count against us.** r near zero in two or more classes. The index would then depend on the genes chosen, not on the genome.
