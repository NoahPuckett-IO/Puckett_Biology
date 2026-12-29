# Frozen plan: the same prediction, from other chromosomes

Written 20 December 2026, about 17:46 UTC, after `FROZEN_PLAN_CROSS_SET.md` was opened and passed (r = 0.82, 0.77, 0.74).

**A flaw in that test.** Set-2 genes are other genes, but they lie in the same genomes. A local change of DNA, inherited by a clade, falls between genes of both sets. So set 1 could predict set 2 without any genome-wide property. The first result therefore shows inheritance, and does **not** show that placement is genome-wide.

**Fix.** Genes of both sets are placed on the chromosomes of one reference genome in Ensembl (medaka for fishes, chicken for birds, human for mammals). In each of 40 random splits, the set-1 index uses regions on half of the reference chromosomes, and the set-2 index uses regions on the **other** half. Predictor and target then share no species, no gene and no stretch of DNA. Score: mean r over splits.

**Null.** As before, with set-1 traits simulated on the tree for every split; the same simulated shocks are used across splits, scaled to each split's fitted covariance. 1,000 simulations.

| | Class | Passes if |
|---|---|---|
| Y1 | Fishes | Holm-corrected P < 0.05 over Y1 to Y3 |
| Y2 | Birds | same |
| Y3 | Mammals | same |

**Negative control, reported beside it.** Indices built on *shuffled* region positions within chromosomes, with the same splits: mean r should be near zero.

**What would count against us.** If r falls to the level of the null, placement is inherited locally and is not a property of the genome.
