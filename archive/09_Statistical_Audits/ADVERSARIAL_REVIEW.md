# Hostile review of manuscripts A and B

Objections still open are in `UNRESOLVED_OBJECTIONS.md`.

*Written by the same AI that did the work. Not an independent review.*

1. **"Local sharing could be assembly error."** Possible in part: a collapsed repeat affects neighbours. It would not explain why the same distance scale appears in two sets of species, but long-read assemblies alone should be tested.
2. **"You only looked at conserved regions."** True. Rearranged parts may behave differently.
3. **"Absence of compensation is a null result."** Accepted. The old title claimed too much and has been withdrawn. Limits on net compensation are now given per dataset.
4. **"The coordination could come from dividing by genome size."** The new test never does so. Each chromosome is compared only with itself.
5. **"You searched until something worked."** The pattern was found by exploration. It was then frozen and passed in insects, amphibians and plants. The failures (fusions in fishes and birds; the growth link in plants) are reported beside it.
6. **"The set point may be a tree artefact."** Two alternative clocks were tried. An unknown error shared by all versions of the tree remains possible.
7. **"AIC comparisons are fragile."** Agreed. The first bird verdict flipped when simulations were redrawn. Thresholds based on the largest of 20 simulations are noisy; use more.
8. **"Theorem 1 is a corollary of Bernstein's theorem."** Yes. Its value is the statement for observable curves and the consequence for a widely used kind of plot.
9. **"The ratio–total test missed a real effect in Lepidoptera."** Correct. Use dated divergences where they exist.
10. **"Many tests were run."** The frozen tests are few and all reported. Everything else is labelled exploratory.

11. **"The same lab, the same pipeline, the same AI."** True. Two databases and two programs reduce the risk, and do not remove it.
12. **"Same-species pairs are too similar to show anything."** They differ in 15 to 70% of regions, and their local variance is about an eighth of that between species. Within that variance the shared part was zero to within 0.2% in all 12 pairs, against 22% between species at the same scale.
13. **"Episodes may be a few outlier genomes."** We no longer speak of episodes. Shifts form a continuum with heavy tails.
14. **"You report the cause as open, yet favour mobile elements."** We did favour them. The test we then froze failed, and we no longer name a leading candidate.

15. **"Placement is just genome size."** Partly true, and most true in birds. In the second bird set nothing else is left. In the other six sets something is.
16. **"Brownian motion fits any trait that related species share, including shared errors."** True. The test against shared error is that two assemblies of one species do not differ. That covers 12 pairs, mostly mammals. A second test is that genomes from other sequencing centres predict a species as well. That holds in six vertebrate sets and cannot be done in moths.
17. **"Your independent program was written by you."** Yes. It catches programming errors and dependence on one measure. It does not catch errors of judgement. We therefore stop at level 3.
18. **"The independent program fails in birds, yet your main program passes."** Correct, and stated wherever birds are claimed. With 22 pairs and a crude measure the power is low, but we do not use that as an excuse to count birds as confirmed.
19. **"The cross-set test was tuned."** Its first version had a flaw that favoured us, found after it was opened. Both versions are reported.
20. **"The 39% depends on a model."** It assumes that variance scales with the pair's regional variance. Simulations with normal and heavy-tailed shifts recover the true value or slightly less. Other scalings were not tried.

## Errors caught and corrected during this work
- Ensembl's `svulgaris` (red squirrel) was matched to the starling. Found because one "same-species" pair shared almost no region length. All affected tests were rerun.
- A frozen test (G2) used chromosomes as the unit where species pairs were needed. It "passed" and was then counted as failed.
- The "constant share" idea was frozen as prediction L7 hours before the pair-by-pair view showed that it was an average over episodes.
- A record noted as a paper by Szabłowski is by Bryc. Caught by checking the DOI.
- A stuck optimiser produced one impossible simulation value. Repaired; all seven tests rerun; verdicts unchanged.
- Two DOIs supplied by literature reports pointed to unrelated papers. Neither was used.
- An insect download failed on over-long requests; it was split into shorter ones and restarted from zero.
- The ends-versus-size test first shared regions between its two measures. Repeated with separate regions: birds unchanged, mammals no longer clear.
- A frozen plan was briefly edited to add a note about the download. The original text was restored, its hash verifies, and the note now has its own file.
- The first numerical check of Theorem 1 by Laplace inversion broke down for exponents below 1. It is now limited to 1 and above, and this is stated.

## Seventh round: after the external audit
10. **"Your 39% is a model artefact."** Partly upheld. The share swings with the noise model; we now give a range, a third to a half, by definition of what is specific to a chromosome.
11. **"Signs agree because of a shared technical bias."** Rejected where testable: 49% for two assemblies of one species against 60% between species, in the same dense maps.
12. **"Removing size kills cross-set inheritance."** Depends on how it is removed; the audit's partial correlation keeps it in fishes and mammals.
13. **"The bird alignment test confirms you."** Only partly. Its own net-length control failed, and gain follows assembly fragmentation. Loss holds.
14. **"The idea is old."** Upheld for the general idea: equilocal heterochromatin, since 1933. We had missed it.
15. **"Two-dial theory is just-so."** It was frozen, tested and failed.

Errors found in this round:
- A lookup in the confound script returned nothing silently and crashed the test; rewritten with a table merge before any result was read.
- Our strict cross-set summary had been read as "leans heavily on size" from one way of removing size only.

## Eighth round: after the second audit
16. **"No pair agrees on all chromosomes, so the claim is false."** The claim was worded too strongly and is corrected. A weak genome-wide factor predicts exactly this (0.01 unanimous pairs expected among 26).
17. **"Three pairs carry the bird result."** True. Expected under heavy-tailed pair effects; it means the result says little about a typical pair.
18. **"The bird result is the chromosome end, not a placement gradient."** Upheld: it lives in one terminal window. Assembly incompleteness there is a live rival.
19. **"Then the whole trait is an end artefact."** Not where resolution allows: dense mammal maps and six other groups keep agreement without the outer 10%, and same-species pairs show nothing.
20. **"You tuned the mammal plan after seeing mammal data."** Partly true: three cross-species comparisons among dog, mouse and rat were printed in a dry run. Those species were removed from the test pairs before freezing, and this is stated in the plan.

Error found in this round: a first rule that matched UCSC codes to species by letters mapped the rhesus macaque to a squirrel; caught on a made-up list before freezing and replaced by a fixed table.

## Ninth round: challenging the third audit as hard as my own work
- **Accepted after independent checks:** the bootstrap defect, Holm, power, the mouse control, matched ends, trimming inside the null, and the M4 concern. All were checked with my own code (`153`, `155`), not the audit's.
- **Challenged:**
  - The audit's pseudocount correction subtracts one constructed series. It leaves W2 at P ≈ 0.026. A permutation null that keeps the data's own noise gives P 0.033–0.073, and 0.088 without the pseudocount. The audit understated the artefact.
  - The audit keeps the frozen P = 0.0057 as the headline. That is on record, but it is not the evidence.
  - The audit's control rule does not catch a control that passes because its scale is degenerate. A diagnostic was added (addendum A4).
- **Turned on my own earlier work:**
  - The per-pair covariate adjustment used in `140` (contiguity) inflates the statistic for any covariate: random covariates raise W2 from 0.049 to about 0.12. Its "survives contiguity" number is withdrawn, and the calibrated version (`158`) replaces it.
  - The methods sentence "a uniform rate difference cancels in the slope" was true only without a pseudocount. It is corrected in manuscript A.
- **Still open:**
  - The fungal negative value (−0.078, bootstrap interval excluding 0, sign-flip two-sided P ≈ 0.06).
  - Species-specific missing GC-rich sequence, tested only indirectly.
  - Whether the bird loss signal is anything more than a rate difference.
