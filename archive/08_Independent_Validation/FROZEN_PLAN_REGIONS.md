# Frozen plan: region-level tests in fishes, birds and mammals
Written 19 December 2026. Seen so far for these three groups: counts of species, anchor genes and regions only. The gene positions were downloaded for the first study, which used them to match whole chromosomes in close pairs. Lengths between neighbouring genes have never been analysed.

**Exploration (Lepidoptera, Wright et al. 2024):** relative lengths of gene-to-gene regions revert to a set point with a half-life of about 0.13–0.21 branch-length units at every scale from 35 kb to 600 kb (about half the tree depth). Deviations are correlated between neighbours (r = 0.22) and uncorrelated beyond about 5 Mb, on the same chromosome or not.

**Hypothesis H (emergent conservation).** Chromosome proportions are conserved because each *local* region reverts to its own set point. Nothing acts on chromosome size itself.
**Rival R1 (free drift):** regional relative lengths are Brownian.
**Rival R2 (chromosome homeostasis):** chromosome size is regulated, so gains in one part are offset elsewhere on the same chromosome. Distant regions on one chromosome must then be *negatively* correlated.
**Rival R3 (chromosome-wide drivers):** distant regions on one chromosome are positively correlated.

Groups: fishes (110 species on the Rabosky tree), birds (57), mammals (101).

| Test | Pass rule |
|---|---|
| V1 reversion | At the scale of single regions, AIC(BM) − AIC(OU) exceeds 10 and the largest of 20 datasets simulated under the fitted Brownian model with lognormal branch rates (sigma 1). H needs at least 2 of 3 groups |
| V2 locality | Mean correlation of neighbouring regions above 0 (95% interval), and mean correlation of regions on the same chromosome separated by more than 1% of genome size below one quarter of that. At least 2 of 3 groups |
| V3 no compensation | Variance ratio VR = variance of whole-chromosome deviation ÷ variance expected from local covariances only (separation up to 1% of genome size). R2 is supported if the 95% interval lies below 1, R3 if it lies above 1, H if it includes 1 |
| V4 one clock at all scales | Half-life for blocks of 4 regions within a factor of 2 of the half-life for single regions, in each group where V1 passes |

"Same chromosome" means together in at least 80% of the species that carry both regions. Intervals: bootstrap over chromosomes (consensus groups).
Power for V1 is computed from simulations with the Lepidoptera variances and a half-life of half the tree depth, before the real data are fitted. If power is under 80% in a group, failure there is called uninformative.
On ultrametric trees an OU model cannot be told apart from a recent speed-up of Brownian change. V1 therefore tests "levels off" and not its cause.
