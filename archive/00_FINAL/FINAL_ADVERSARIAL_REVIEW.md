# Final adversarial review

For each surviving conclusion: the strongest attack we could construct, the test, and the verdict. Earlier attacks are in `09_Statistical_Audits/ADVERSARIAL_REVIEW.md`, `RESPONSE_TO_EXTERNAL_AUDIT.md`, `RESPONSE_TO_SECOND_AUDIT.md` and `RESPONSE_TO_THIRD_AUDIT.md`. Tests run in this round are marked **new**.

## D1. Chromosomes of a pair shift in the same direction

| Attack | Test | Verdict |
|---|---|---|
| Assembly or annotation error tied to chromosome ends affects all chromosomes of a genome | 12 same-species assembly pairs (dense maps): −0.010, 49% sign agreement | **Survives.** Older assemblies carry a small shared error (0.046); bird and mammal set-1 close pairs do not exceed it |
| Different annotation pipelines | NCBI shifts on one chromosome predict Ensembl shifts on others (0.10, P = 0.0002) | Survives |
| Sequencing-centre batches | Prediction only from other centres, six vertebrate sets (P ≤ 0.002) | Survives in vertebrates; **untestable in moths** (87% one centre) |
| **New.** A genome-wide difference in *amount* of change, interacting with a length or position covariate, imitates coordination. This mechanism sank the bird loss result | `160`: region-length ratios permuted within pair and quintile of region length, which keeps amount and length dependence and destroys only the link to position | **Survives in all 15 animal and plant sets.** Null centres −0.005 to 0.007; observed 0.031–0.296, above all or all but one of 100 permutations (Lepidoptera: all 50). Fungi inside the null |
| Pipeline bias that is not about amount | Positions permuted within chromosomes (U3; for fungi 500 times, `159`): null centre 0.004 | Survives |
| Non-independent pairs, pseudo-replication | Disjoint pairs; each of 92 orders counted once (57%) | Survives |
| Analysis flexibility | 72 variants (54.1–57.8%, all P ≤ 0.0001); frozen tests in six new lineages | Survives |
| One AI wrote both programs | Second program in JavaScript from the claim, not the code; external audit's own code (first audit) | **Partly survives.** Not independent of the author; needs human replication |

## D2. Placement is inherited

| Attack | Test | Verdict |
|---|---|---|
| Local inheritance (shared neighbouring DNA) passes for genome-wide | Frozen strict test: different chromosomes for predictor and target | Survives (r = 0.60–0.74) |
| Genome size drives it | Partial out size, chromosome number, contig length | Survives in six of seven sets within data sets; **fails in bird set 2**; across sets method-dependent |
| Tree misspecification | Three bird tree versions, OU against BM (rebuild log) | Conclusions unchanged; tempo not inferred |
| Permutation reuses the fitted tree weight (third audit) | **New this programme.** h refitted per permutation (bird W4) | Survives (P = 0.001) |

## The loss result

**Generality: the frozen mammal test failed** (Holm P = 0.065; one pair supplies 96% of the signal).

| Attack | Verdict |
|---|---|
| A rate difference passed through the pseudocount produces the statistic (third audit; my calibrated null) | **Does not survive cleanly:** P 0.03–0.09. Downgraded to marginal |
| GC-rich, poorly assembled ends | Not supported (one end only; GC relation has the wrong sign; calibrated adjustment) |
| Carried by few pairs | Yes: the top three pairs supply 77%. Robust to trimming within the null, but fragile |

## The mammal net-length result (new, 22 December)

| Attack | Verdict |
|---|---|
| One pair carries it | No: leave-one-out 0.171–0.244 |
| Pipeline bias | No: scrambled positions centre at 0.000, P = 0.001 |
| Assembly gaps | **Partly open.** Unknown bases are themselves shared across chromosomes (0.136). Net shifts do not track them (r = −0.08), but 11 pairs is few |
| Chosen after the fact | The test was listed in the plan, but with no pass rule. Supporting evidence only |

## Fungi

| Attack on our reading "not detected" | Verdict |
|---|---|
| "Fungi show the opposite pattern" | **Not established.** 15 of 17 pairs negative (P = 0.026, post hoc); two-sided P 0.08 against both nulls; no single pair drives it |
| "The pipeline creates negative values with few chromosomes" | Not found: pipeline null centre 0.004 |
| "Fungi lack the trait" | Not established: low signal to noise (8.8% of chromosomes above noise, like mammal set 1 with 8.3%) **and** few chromosomes (125, against 613–869 in bird and mammal sets) |

## Statistical inconsistencies resolved in the programme

- **Two versions of the agreement statistic appear in the archive.** One is the precision-weighted raw slope (`148`, coverage matrix, Table 1). The other is the standardised slope (`85` standard, earlier group tables, Table 2). They differ in size (for example moths 0.126 against 0.148), never in conclusion. Both are labelled.
- **Bootstrap with collapsed repeats** (mammal script `151`): corrected by addendum A1.
- **Covariate adjustment per pair inflates the statistic** (`140`): calibrated replacement (`158`); number withdrawn.
- **Noise variance in the shared-part model:** replaced by model-free estimators; range reported.
- **Wrong null in G2:** redone; the test failed.

## Residual weaknesses we could not remove

1. **No human replication.** The single largest weakness.
2. **Region-based measurement.** Rearranged segments and repeats are invisible; the measure depends on annotation of conserved genes.
3. **Batch structure in moths**, the largest data set.
4. **Short-read assemblies** in most bird and many fish genomes.
5. **No mechanism.**
6. **Prior-art search finite.** Cytogenetic precedents show the general idea is old.

## Verdict

D1 and D2 survive every attack we could construct with the data available, including a new null modelled on the artefact that undid the bird loss result. They are **robust within this analysis pipeline**. Whether they are robust to independent human analysis is unknown.
