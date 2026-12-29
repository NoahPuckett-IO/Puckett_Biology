# Discovery validation ledger

Updated 20 December 2026. One row per finding. A finding moves up only when a named piece of evidence meets the rule for that level. More work of the same kind does not move it.

## The levels, as we apply them

| Level | Name | Rule |
|---|---|---|
| 1 | Exploratory observation | Seen in data that also suggested it, or its own frozen test failed or did not decide |
| 2 | Statistically supported | Passed a test with the right unit of replication, and a frozen test or a second data set |
| 3 | Independently implemented and verified by computation | A second program, sharing no code with the first, gives the same verdict |
| 4 | Independently replicated | **People other than us** obtain it, from their own pipeline or data |
| 5 | Original discovery with robust evidence | Level 4, and an expert-level prior-art check |
| 6 | Externally reviewed or published | Peer review |

**Nothing here is above level 3.** Every check was made by one AI. New species tested under a frozen plan are stronger evidence than a rerun, and we mark them **N**. They are still *our* verification, so they do not count as level 4. If you define level 4 as "new data under a frozen plan", findings 1 and 2 would meet it.

## Findings

| # | Finding | Level | Evidence for this level | Against it, or missing | Needed for the next level |
|---|---|---|---|---|---|
| 1 | Chromosomes of a species pair shift DNA toward ends or middles in the same direction | **3** (pooled, moths, fishes, squamates, amphibians, sharks, other insects) **N** | Frozen passes in insects, amphibians, plants, sharks, reptiles, new amphibians, invertebrates. Clean-room program: P = 0.00005 over 180 pairs; moths P = 0.0002. Two assemblies of one species: nothing. **External audit's own code on this archive: 55.9%, all eight vertebrate sets above half. 72 ways of analysis: all P ≤ 0.0001. Dense maps: 60% between species, 49% within one species** | Clean-room program does **not** confirm birds (P = 0.17), mammals (0.19), reptiles (0.15) or plants (0.28) alone: these stay at **2**. Birds strengthened by alignments (loss placement, frozen, P = 0.0057, clean control), but that test's net-length control failed | Another group repeats it, best from whole-genome alignments |
| 2 | Placement is an inherited trait of the whole genome | **3** (pooled, moths, other insects) **N** | Seven sets: the tree beats no inheritance by 42–186 AIC units. Frozen strict test passed in fishes, birds, mammals. Clean-room program: pooled P = 0.001, insects 0.005, moths 0.02. Holds when predictors come from other sequencing centres (six vertebrate sets, P ≤ 0.002) | Clean-room: fishes 0.06, mammals 0.05, birds 0.55. These stay at **2** | As above, with the index computed by others |
| 3 | Inheritance goes beyond genome size and chromosome number | **1** | Within six of seven sets, P ≤ 0.0005 | Exploratory. Fails in bird set 2 (P = 0.38). Across data sets only mammals pass (P = 0.04) | A frozen test in new species |
| 4 | **Restated:** between a third and a half of a chromosome's shift is shared by its genome, depending on whether local clusters of change count as chromosome-specific | **2** | Without any noise model: 34–44% (15 groups), 34–52% (dense maps). The model computation was reproduced by the external audit's own code (level-3 check of the *computation*) | The model's 39% depended on assumed noise, which was too small. The quantity is definition-dependent, so the *number* is not raised | A definition agreed with experts; dense maps for more groups |
| 5 | Shifts form a continuum, not a separate class of events | **2** | Better prediction of left-out groups in four comparisons | Model comparison, not proof. Replaces our own earlier reading | Second implementation |
| 6 | In birds, longer regions go with fuller chromosome ends | **2** | Both data sets, P < 0.0001, index and size from different chromosomes | Exploratory origin. Not seen in total assembly length, nor in close pairs of set 2. Absent or unstable in other groups | Frozen test in new birds; complete assemblies |
| 7 | Both ends of a chromosome take part | **1** | Moths, and dense maps of 37 pairs (P = 0.001) | **Frozen test failed to decide** (Q = 0.45, −0.12 to 0.92) | Centromere positions; dense maps for new species |
| 8 | In plants, the gene-poor end carries most of the shift | **1** | P = 0.0004, 16 pairs | Exploratory | Frozen test with mapped centromeres |
| 9 | Introns and gaps between genes shift together, on different chromosomes | **2 N** | 251 vertebrate pairs, P < 0.0001; frozen P = 0.045 | Narrow frozen pass; absent in sharks, insects, plants | Second implementation |
| 10 | Base composition shifts in the same direction across chromosomes | **2** | Frozen test G1, 40 pairs | One implementation | Second implementation |
| 11 | Fused moth chromosomes follow current, not ancestral, position | **1** | Clear contrast and clean placebo | Exploratory; frozen extension to fishes and birds **failed** | Frozen test in new Lepidoptera |
| 12 | Size change is local, within about 1% of the genome | **2 N** | Frozen repeat in new fishes, birds, mammals | One implementation | Second implementation |
| 13 | Relative region size has a set point in Lepidoptera | **1** | One data set, one tree | No second data set | Fifty new genera |
| 14 | A constant ratio can produce any curve a + c\|U\|^p with 0 ≤ p ≤ 2, and none above | **3** | Proof, re-derived; second numerical route | Closest paper read through an automatic account; three papers unread | A mathematician checks proof and priority |
| 15 | The curve hides the ratio | **3** | Proof and numerical check | As above | As above |
| 16 | Ratio–total test of proportional change | **2** | Proof for a known ratio; level 4–7% in simulation | Normality; modest power | Second implementation |
| 18 | **Where DNA is *lost* differs between sister lineages, in the same direction on more chromosomes than chance allows** (birds; 52% of chromosome pairs, no pair unanimous; carried by the outermost window at one end) | **1 N** (was 2) | Frozen W2 on alignments, 26 pairs, P = 0.0057, Holm-corrected; same-species control clean (P = 0.81); survives removing contiguity (P = 0.0001; that adjustment was biased, see `158`). **Ninth round: against a calibrated null that keeps each pair's rate difference and noise, P 0.033–0.073 (0.088 without pseudocount)** | One group, one reference (chicken), mostly short-read genomes from few projects; small effect (0.05) | Long-read birds; other clades; another implementation |
| 19 | Gain placement differs the same way | **Not supported** | Frozen W3 passed (P = 0.0013) | Follows assembly fragmentation (r = 0.82) | Long-read assemblies |
| 20 | Two dials on one landscape explain placement | **Rejected** | – | Frozen D1, D2, D3 failed | – |
| 21 | Placement index of birds from alignments (no genes) is inherited and matches the gene-based index | **2 N** | W4 r = 0.61 (P = 0.0005), 0.64 in never-used species; agreement with gene index 0.88 and 0.79 | Beyond size: 0.23 overall, none in new species | As finding 2 |
| 17 | The same pattern in fungi | **Not supported** | – | Frozen tests U1, U2 and U4 **failed** (17 pairs; −0.08, P = 0.97) | Power was 53–86% as planned, about 26% given how small fungal shifts are |

## Moves in this round

| Finding | From | To | Evidence that moved it |
|---|---|---|---|
| 1 | 2 | 3, for six groups and pooled | Clean-room program in another language |
| 2 | new | 3, pooled, moths and insects | Frozen strict test, then clean-room program |
| "Episodes" | 2 | **Withdrawn** | A continuum predicts better; the word implies timing |
| "Both ends and middles" | 2 | 1 | Own frozen test did not decide |
| "Growth explains none" | 2 | **Withdrawn for birds** | Regression on the whole tree |

## What we verified ourselves, and what nobody has

| Kind of check | Done? |
|---|---|
| Frozen plan, hashed before the data were opened | Yes, on this machine only |
| New species, new genes, new download | Yes |
| Second program in another language | Yes, same author |
| Clean rebuild from an empty folder | Yes, see `09_Statistical_Audits/REPRODUCTION_CHECK.md` |
| Public time stamp (registry, preprint) | **No** |
| Repetition by another person or group | **No** |
| Review by an expert | **No** |
| Experiment | **No** |

## Moves in the seventh round (external audit, alignments)
| Finding | From | To | Evidence |
|---|---|---|---|
| 4 | 39% (32–46%) | **Restated as a third to a half** | Noise model under-stated noise; noise-free estimators |
| 1, birds | 2 | 2, strengthened | Frozen loss test on alignments; net control failed |
| 3 | 1 | 1, weaker in birds | No inheritance beyond size in never-used birds; in fishes and mammals the audit's way of removing size keeps it |
| 18 | new | 2 | Frozen alignment test |
| 19, 20 | new | not supported / rejected | Artefact; frozen theory test failed |

The external audit used **our** archive. It counts as an independent computational check of the code and numbers, not as replication, and moves no finding above 3.

## Moves in the eighth round (second audit; attacks with existing data)
| Finding | From | To | Evidence |
|---|---|---|---|
| 18 (bird loss placement) | 2 | **2, narrowed** | Statistic confirmed by a second auditor (0.049, P = 0.005). Weak (52% agreement), in the outermost window at one end only, carried by three pairs. Assembly incompleteness of GC-rich ends not excluded |
| 21 (bird index by alignments) | 2 | **1 for "inherited placement along chromosomes" in birds** | Without end windows the alignment index no longer agrees with the gene-based index and is barely inherited (r = 0.26, P = 0.05) |
| 22 (new) The shared shift is a gradient along chromosomes in moths, fishes, squamates, plants, other insects, sharks and dense mammal maps; it vanishes without the ends in sparse bird and mammal sets | – | **1** | Exploratory (`148`, `152`); sparse sets lose leverage when ends are cut, so this does not show two classes |
| Mammal alignment test | – | **frozen, not yet opened** | `FROZEN_PLAN_MAMMAL_ALIGNMENTS.md`; awaits the UCSC allowance reset |

## Moves in the ninth round (third audit by another AI system; my calibrated nulls)
| Finding | From | To | Evidence |
|---|---|---|---|
| 18 (bird loss placement) | 2, narrowed | **1** | Pure rate difference + pseudocount produces the statistic on its own (0.099 without noise). Calibrated permutation null: P 0.033–0.073 with pseudocount, 0.088 without (`155`). Frozen P 0.0057 kept on record. GC-rich ends and contiguity do not explain it under calibrated adjustment (`157`, `158`) |
| 21 (bird index by alignments, W4) | 1 for "along chromosomes" | unchanged | Refitting the tree weight in every permutation leaves W4 at r 0.576, P 0.001 |
| 1, 2 (gene placement) | 3 / 2 | unchanged | Gene-based, not affected by the pseudocount. Coverage matrix: 15 animal and plant sets pass, fungi fail (`COVERAGE_MATRIX.md`) |
| Mammal alignment test | frozen | **frozen + hashed addendum, not yet opened** | Corrected bootstrap, calibrated-null gate, completeness checks, two implementations; earliest stage 1: 21 December 2026, 21:00 UTC |

The third audit reproduced numbers from this archive with code that imports this archive's tables. That is computational reproducibility, not independent replication, and moves nothing up.

## Final round (21 December 2026): closure
| Finding | Level | What changed |
|---|---|---|
| 1 | **3 N** (unchanged) | New amount-preserving null (`160`). Within each pair, region-length ratios were permuted inside quintiles of region length, keeping amount and length dependence. Null centres −0.005 to 0.007; observed agreement above all or all but one of 100 permutations in all 15 animal and plant sets. The attack that sank the bird loss result does not touch the gene-based finding |
| 17 (fungi) | Not supported (unchanged) | `159`: two-sided P 0.08 (sign flips and pipeline null); 15 of 17 pairs negative against 10.9 expected (P 0.026, post hoc); signal to noise low (8.8% of chromosomes above noise, similar to mammal set 1) and few chromosomes. Weak opposite tendency possible, unconfirmed |
| 18 (bird loss) | 1 (unchanged) | Mammal frozen test scheduled (stage 1 not before 21 Dec 21:00 UTC); see `08_Independent_Validation/MAMMAL_STATUS.md` |
| All | – | Definitive ledger with importance, originality, effect size, uncertainty: `00_FINAL/DISCOVERY_AND_ORIGINALITY_LEDGER.md` |

## Mammal test opened (22 December 2026)
| Finding | Level | What changed |
|---|---|---|
| 18 (loss placement) | 1 | **Frozen mammal test failed** (Holm P 0.065; one pair carries it). Not supported as a general claim |
| 1 (agreement across chromosomes) | 3 N, unchanged | Gene-free support from net length in 11 mammal pairs (0.217, P 0.0001; clean control); no pass rule, so no move |
| 21 (alignment index) | Birds unchanged | Inheritance not confirmed in mammals (M4 failed); index matches the gene-based one (M5, r 0.80, P 0.0002; within pairs P 0.11) |
