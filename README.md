# Puckett_Biology

*Noah Puckett · 18 to 29 December 2026 · analysis, code and text by Claude, an AI system, under my direction*

**In one sentence.** When two related species differ in how much DNA sits near their chromosome ends, the chromosomes of a genome tend to differ in the same direction, and that pattern is inherited in animals and plants.

A study of public genome data: 15 sets of animals and land plants, 447 pairs of related species, with the main predictions written down and hashed before the data were opened. Tests that failed are reported next to the ones that passed.

None of it has been peer reviewed. No person has rerun the code or checked the statistics; every check so far was made by an AI system. The cause of the pattern is unknown. One researcher in the field was emailed about the main result in December 2026.

**Start here:** the [paper](papers/placement/placement.pdf), or the [one-page summary](archive/00_FINAL/ONE_PAGE_SUMMARY.md).

**Folders.**
- **findings/**: one folder per result, with the claim, the evidence, the limits and the scripts behind it.
- **papers/**: the two write-ups, with built PDFs.
- **attempted/**: tests that failed and claims that were withdrawn, with the reason for each.
- **archive/**: the complete research record: code, gene positions, 220 result tables, frozen plans with hashes, audits and the log.
- **tools/**: the PDF renderer and a script that checks the numbers on this page.

**Reading.** Every write-up outside archive/ has a typeset PDF next to it, in the house style described in [STYLE.md](STYLE.md).

**Status labels.** *replicated in new species*: passed a test frozen before the new data were opened, and a second program agrees on the pooled result. *supported*: passed a frozen test or appears in a second data set. *exploratory*: found while looking, not yet tested on fresh data. *failed*: a frozen test did not pass. None of these labels means that other people have replicated a result. Nobody has yet.

## Results

| # | Finding | Status | Key number |
|---|---|---|---|
| 1 | [Chromosomes of a species pair shift DNA in the same direction](findings/01-Shared-Shift) | replicated in new species | 56% of chromosome pairs agree, against 50% by chance. Six of six frozen tests in new lineages passed. |
| 2 | [Placement is an inherited trait of the genome](findings/02-Inherited-Placement) | replicated in new species | Relatives predict a species with no species, gene or chromosome in common: r = 0.74 in fishes, 0.67 in birds, 0.60 in mammals. |
| 3 | [In birds, longer regions go with more DNA near the ends](findings/03-Bird-Ends-And-Size) | exploratory, in two data sets | A 1% lengthening is about 1.4% at the ends and 0.6% at the centres. |
| 4 | [Size change is mostly local](findings/04-Local-Size-Change) | supported | Neighbouring regions correlate at 0.20 to 0.51, fading within about 1% of the genome. |
| 5 | [Introns and the gaps between genes shift together](findings/05-Introns-And-Gaps) | supported, vertebrates only | ρ = 0.46 over 251 pairs. The frozen repeat passed narrowly, P = 0.045. |
| 6 | [Base composition shifts in step across chromosomes](findings/06-Base-Composition) | supported | Agreement 0.20 between species, 0.009 within a species. |
| 7 | [Shifts form a continuum](findings/07-Continuum-Of-Shifts) | supported | A heavy-tailed continuum beats two classes in four of four comparisons. |
| 8 | [A constant ratio can imitate any scaling law up to the square](findings/08-Constant-Ratio-Laws) | proved, proofs not checked by a person | Every law a + c·\|U\|^p with 0 ≤ p ≤ 2 can arise exactly, and none with p > 2. |

Finding 1 is a modest effect, and it is weakest in birds. The moth and butterfly genomes come almost all from one sequencing centre, so a technical effect cannot be excluded in that set.

![Shared shifts across chromosomes](archive/07_Figures_and_Visualizations/figure_E_shared_shift.png)

**What is new.** Cytologists have known since the 1930s that a genome often places heterochromatin alike on all its chromosomes. We found no earlier test of whether *differences between related species* agree across chromosomes, and no earlier prediction of such a measure from relatives. The search was finite. See [the prior-art matrix](archive/10_Literature_and_Novelty/PRIOR_ART_MATRIX.md).

## Tests that failed

| Test | Result |
|---|---|
| [The same pattern in fungi](attempted/Fungi) | failed: agreement −0.078 over 17 pairs, P = 0.97 |
| [DNA loss as the part that agrees, in mammals](attempted/DNA-Loss) | failed: corrected P = 0.065, and one pair supplies 96% of the signal |
| Recent repeats explain which ends grew | failed: P = 0.21 and 0.67 on two repeat tracks |
| Two global rates of gain and loss | failed: all three predictions |
| Fused chromosomes follow their current position, in fishes and birds | failed: P = 0.27 |
| Both chromosome ends take part | did not decide: Q = 0.45, interval −0.12 to 0.92 |

The full list, with the withdrawn claims, is in [attempted/](attempted/).

## Papers

- [Shifts in where DNA lies along chromosomes are shared by the chromosomes of a genome and inherited in animals and plants](papers/placement/placement.pdf) (findings 1 to 7)
- [Comparing parts with the whole: a constant ratio can imitate any scaling law up to the square](papers/constant-ratio/constant_ratio.pdf) (finding 8)

## Checking the results

- **Quick check, seconds.** `python tools/check_numbers.py` compares the numbers on this page with the stored tables and verifies the hash of every frozen plan. It needs only Python 3 and runs on every push.
- **Recompute the main results, seconds.** The folders for findings 1, 2 and 8 and for the two main failed tests each hold a short `verify.py`, which recomputes the numbers from per-chromosome, per-species or per-window data with the Python standard library.
- **Second program, seconds.** `sh findings/01-Shared-Shift/recheck.sh` recomputes finding 1 from raw gene positions, with separate code in another language. It needs Node.
- **Full rebuild, about two hours.** Run `archive/05_Data_and_Provenance/fetch_external.sh`, then `archive/06_Reproducible_Code/run_all.sh`. One input has to be downloaded by hand. In a clean copy on the original machine, 218 of 218 regenerated tables matched. See the [reproducibility report](archive/00_FINAL/FINAL_REPRODUCIBILITY_REPORT.md).

The hashes show that the plans have not changed since they were hashed. They were made on the analysing machine, with no outside time stamp.

**What would help most.** Someone repeating finding 1 with their own code on long-read genomes, or pointing to an earlier paper that already shows it. Please open an issue.

## License

Code and text are under the [MIT License](LICENSE). Data from other sources keep their own terms; see [NOTICE.md](NOTICE.md).
