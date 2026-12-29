# Proposed pre-opening addendum | review before adoption

This audit examined source text and synthetic examples only. It is not a registration. Preserve the old hashes, log adoption time and state whether any mammal outcomes have been seen. Changes after unblinding must be labelled exploratory.

1. **Bootstrap defect.** In 151_mammal_nets_test.py, T_vs_I (M2b) and the large versus small comparison (M6) draw pair IDs with replacement and filter using isin. A draw [A,A,B] becomes [A,B]. This loses multiplicity and changes uncertainty. Keep frozen outputs for audit. Use the companion's paired resampling with repeated rows for corrected estimates, separately labelled. It uses the original chromosome-weighted numerators and denominators, 20,000 draws, seed 209. If eligible sets differ or a component is undefined, flag it for review. The supplied percentile tail implements the original convention, not an exact randomization probability.
2. **Primary correction.** The plan specifies Holm across M1, M2a and M4. Script 151 writes raw P values. Report both. The companion uses ordered factors 3, 2, 1 with a running maximum. Never substitute the smallest raw P or drop a failed outcome. M2b, M2c, M5 and M6 are outside the primary family. Treat tests of competing explanations cautiously.
3. **Completeness.** Script 151 can silently skip unavailable files and proceeds from controls to tests without enforcing decisions. Before opening, independently verify both stages for every selected assembly, request logs, coverage, exclusions, no duplicate species across test pairs, same-species controls, genome builds, track identity and phylogenetic disjointness. Check that concatenated pair indices match the selection rows. Distinguish a missing request from a valid empty alignment. Declare both required usable counts for M1 and M2a. Enforce ≥10 usable test pairs and ≥3 controls. If either loss control has P < 0.05 or is missing, make no mammalian loss claim. A non-significant control is weak evidence with three pairs. Compare assembly quality. Report any shared control and test assemblies.
4. **M4 permutation sensitivity.** The inherited index concerns net size, not the loss statistic. The matrix K uses a parameter fitted on the observed training trait. The frozen permutations reuse K. Add a sensitivity refitting that parameter in each permutation and keeping one permutation consistent across splits. Check finite predictions and no missing values propagating into P values. Separate any effect of size and sequencing centre. A positive M4 alone cannot validate inferred deletions.
5. **Power.** Script 149 uses P < 0.05 for an individual endpoint. My approximate simulation under the same heavy-tailed model with independent Gaussian errors gives 59% and 65% at nominal rho 0.049 with 14 and 18 pairs. At 0.05/3 these become 44% and 50%. These thresholds bracket the Holm decision for a given raw P. Exact joint power needs the dependence among all three endpoints. The simulated mean normalized score is about 0.038, below nominal rho. Simulation uses fixed null quantiles, not the exact conditional sign test. A negative test may be inconclusive.
6. **Interpretation.** M2a averages the two ends. Show each separately on matched chromosomes as a secondary diagnostic. A significant M2c by itself cannot establish a smooth gradient. Avoid inferring an anatomical direction from reference coordinates. Compare species loss fractions and local totals as in READ_FIRST.md. Keep data-dependent extra tests exploratory.

## Local workflow

After both download stages have been independently verified and frozen 151 summarise has run, from this folder:

    python mammal_checks.py design ../06_Reproducible_Code/tables

This checks the summary layout and counts only. It cannot certify that all requests were made. Do not open outcomes until the design is eligible. Evaluate controls first. After the frozen open command creates mammal_test.csv, run:

    python mammal_checks.py review ../06_Reproducible_Code/tables

The companion is synthetic-tested and has not been tested on real future results. Run without Python's -O flag. Keep all console outputs. It never connects to a server or changes the frozen files. If it stops, investigate the reason and preserve the failure.
