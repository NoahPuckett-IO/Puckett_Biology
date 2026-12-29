# Frozen plan for the Phase II external tests
Written 19 December 2026 before any outcome below was computed. Until now only file headers, species names and counts of eligible species had been looked at.

## What each test counts as
- **X1 (external, different trait and organism data).** AVONET bird body measurements (Tobias et al. 2022) with the bird time tree of Claramunt et al. 2025. Neither was used in Phase I. It tests the *statistical theory*, not chromosomes.
- **X2 (new analysis, partly seen species).** Whole-tree model of bird chromosomes. Phase I compared 30 bird *pairs*; the matrix of all birds on a tree has never been built. New external input: the tree. Not fully independent, because some species were in those pairs.
- **X3 (new covariate on seen pairs).** Phase I mammal and bird pairs, with divergence times from external trees (Upham et al. 2019; Claramunt et al. 2025). Internal validation only. Low power expected (at most 76 pairs).

## X1. Does the sampling-of-divergence theory predict apparent "laws" in unrelated data?
Traits: natural logs of Beak.Length_Nares, Beak.Width, Beak.Depth, Tarsus.Length, Wing.Length, Tail.Length. Dropped in advance: culmen, Kipp's distance, secondary, hand-wing index (redundant or derived) and mass (volume). Species with any inferred morphological trait or fewer than 4 individuals are dropped.
U = mean, s2 = variance (n-1) of the six log differences. Designs, each one random disjoint set of pairs (seed 2026): (a) same genus; (b) same family, different genus; (c) same order, different family; (d) equal mixture of a, b and c; (e) same genus, tree divergence in the narrowest central third of log time; (f) same genus, divergence sampled uniformly in log time.
Prediction P: from U values alone, estimate the mixing distribution G (nonparametric ML), draw s2 = rho*V*chi2_5/5 with rho = mean(s2)/mean(U^2), and fit p as for the real data (100 draws).
- **X1a passes** if the observed p (median loss) lies inside the central 95% of predicted p in at least 5 of 6 designs.
- **X1b passes** if, in held-out families (10-fold), the two-constant theory curve has gamma deviance no more than 0.02 above the three-constant power law, in designs a and d.
- **X1c (constant share itself)**: time exponents of U^2 and s2 over designs a-c pooled, family bootstrap. Constant share is rejected if the 95% interval of the difference excludes 0. Either answer is informative: no direction is predicted.

## X2. Do bird chromosomes have set points in relative size?
Units: chicken chromosomes; homologue = reciprocal 80% of shared single-copy genes, at least 4 genes; autosomes only. Keep units present in >=60% of species, then species with >=60% of those units. Relative size = log length minus species and chromosome effects (alternating means). Models as in script 13.
- **X2a passes** if OU beats BM for relative sizes by AIC > 10 AND by more than the largest of 40 datasets simulated under the fitted BM with lognormal branch-rate variation (sigma 1).
- **X2b passes** if the half-life of relative sizes is shorter than that of mean size (parametric bootstrap not attempted; direction only).
- **X2 fails** if BM is within 2 AIC units or better.

## X3. Does specific variance grow more slowly with time than shared variance?
Slopes of ln E[U^2] and ln E[s2] on ln time (gamma quasi-likelihood), pairs pooled with a group intercept.
- **Passes** if difference (shared - specific) has a 95% bootstrap interval above 0. Fails to support if it includes 0; contradicts if below 0.

No threshold will be changed afterwards. Anything else done with these data is exploratory.
