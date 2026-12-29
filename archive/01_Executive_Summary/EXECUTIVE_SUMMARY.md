# Executive summary

*Final round, 21 December 2026. The plain-English one-page explanation and all closure materials are in `00_FINAL/`; this page is the technical summary.*

**Question.** Species differ in how their DNA is spread between the ends and the middles of their chromosomes. Is that a matter of single chromosomes, or of the whole genome?

**Answer.** Both. Between a third and a half of the difference belongs to the whole genome, and the rest to single chromosomes. The exact share depends on how local change is counted. The genome-wide part behaves like an inherited trait, as body size does. Measured on half of a species' chromosomes, or on its relatives, it predicts the species well.

## What we found
1. **Chromosomes agree.** In 447 pairs of related animals and plants, chromosomes shift in the same direction more often than chance (56% of chromosome pairs, against 50%), in all 72 ways of analysis we tried. Two assemblies of one species share nothing, so assembly error does not explain it. In the final round it also survived a null that keeps each genome's amount of change and scrambles only its position (all 15 animal and plant sets).
2. **It is inherited.** In a test fixed beforehand, we predicted fishes, birds and mammals from relatives that shared no species, gene or chromosome with them. All three passed (correlations 0.74, 0.67, 0.60). It also works when the relatives were sequenced by other centres.
3. **A second program agrees in general**, and in moths and other insects on their own. It does not confirm the result in birds.
4. **Genome size is part of the story.** In birds, longer stretches between genes go with fuller chromosome ends. Once size is removed, inheritance remains in six of seven data sets, and disappears in the second bird set.
5. **It did not extend to fungi.** A planned test in a third kingdom failed. It had limited power, so we claim animals and land plants only. A final look found fungal shifts close to noise and a weak, unconfirmed tendency in the opposite direction.

6. **An external audit** by another AI reproduced our numbers from this archive. Every difference came from which genes were used. It showed that our 39% depended on an assumed noise level that was too low, so we now give a range.
7. **Alignments in birds, without genes:** where DNA is *lost* differs between sister species, with a weak tendency for chromosomes to go the same way (planned test, clean control). About 52% of chromosome pairs agree in direction, against 50% by chance; no pair agrees on all 16 chromosomes. The planned result for gains probably reflects poorly assembled genomes. A simple theory with two global rates, one for gain and one for loss, failed its planned test.

8. **A second audit and our own attacks on the bird loss result.** The number is right. But it sits in the outermost megabase at one end of the chicken chromosomes and rests on few pairs. Recombination and population size, tested as causes, were not supported.
**A third audit, and my check of it, weakened the bird loss result further.** A plain difference in how much DNA each species loses can, through a small constant added before taking logarithms (a "pseudocount"), produce agreement across chromosomes on its own. Against a null that keeps that effect and the data's own noise, the bird result is marginal (P 0.03–0.09, not 0.006). GC-rich chromosome ends and assembly fragmentation do not explain it either. **We no longer count it as established.**
9. **The planned mammal test failed.** Controls were clean, but none of three main predictions passed the correction fixed in advance (all P = 0.065), and one pair (horse–pig) carries the loss signal. We no longer propose DNA loss as the part that moves. In the same alignments, net length agreed across chromosomes without using genes (0.217, P = 0.0001), which supports finding 1.
10. **Coverage across life.** The placement pattern (finding 1) is found in all 15 animal and land-plant sets tested, including six tested under plans fixed in advance, and is absent from same-species controls. It fails in fungi, where the value is slightly negative. Effect sizes vary tenfold, smallest in birds. The specific claim about DNA *loss* is not supported (birds marginal, mammals failed). Many lineages are untested (`08_Independent_Validation/COVERAGE_MATRIX.md`).

## What we took back
- **"Rat explains the failed control".** Mouse drives it; in mouse almost every window has a net difference of exactly zero.
- **"The bird loss result has P = 0.006".** True of the frozen test only; against a calibrated null it is marginal.
- **"Episodes".** We had said that shifts come in rare bursts. The data fit a smooth range from small to large better, and living species cannot tell us when anything happened.
- **"Both chromosome ends".** Our planned test did not settle whether one end or both take part.
- **"Growth plays no part".** Wrong for birds.
- **"39% is shared".** One model's value; now a third to a half.
- **"Nobody had the idea before".** Cytologists described heterochromatin at the same place on all chromosomes of a species from 1933 on. What is new is the measurement and test for DNA between genes, across many species.

## What we do not know
- **The cause.** Planned tests of recombination (through base composition) and of recent repeats gave no support. Whether DNA loss is the component that moves is not established (birds marginal; mammal test failed).
- **Whether someone saw this before.** The general idea is old (see above). For the specific test we found nothing. The Seixas et al. 2021 figure is known from the authors' script: a pooled curve, no test.

## How far to trust it
One AI did all the work, on public data. Plans were fixed in advance, but only on our own machine. **No finding is above level 3 of 6** in our validation ledger: higher levels need other people. What an expert would need is in `02_Research_Manuscripts/EXPERT_AND_SUBMISSION_PACKAGE.md`.
