# Chromosomes of a species pair shift DNA in the same direction

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** When one species has more DNA near the ends of one chromosome than its relative does, its other chromosomes tend to show the same difference: 56% of chromosome pairs agree, against 50% by chance.

**Status.** Replicated in new species under plans frozen in advance. No other people have replicated it.

## The question

Take two related species and one matched chromosome. Compare the lengths of the regions between conserved neighbouring genes. The **shift** of that chromosome is the slope of the log length ratio on closeness to the chromosome end, holding region length constant. It is positive when the second species has relatively more DNA near the ends. A uniform change in genome size leaves it at zero.

Do the shifts of different chromosomes in the same pair of species agree?

## The result

Across 15 sets of animals and flowering plants, 447 species pairs:

- 56% of chromosome pairs shift the same way, from 51.9% in one bird set to 63% in one amphibian set. Dense gene maps of 41 mammal pairs give 60%.
- One plant pair counts in the coordination test and has too few usable chromosomes for the direction count, which therefore rests on 446 pairs.
- The coordination statistic is positive in all 15 sets, from 0.016 in birds to 0.296 in amphibians.
- Between a third and a half of a chromosome's shift is shared by its genome. The value depends on whether local clusters of change count as chromosome-specific.

| Test fixed in advance | Pairs | Coordination | P |
|---|---|---|---|
| Sharks and rays | 10 | 0.065 | 0.0006 |
| Reptiles, new species | 15 | 0.089 | 0.0005 |
| Amphibians, new species | 4 | 0.296 | 0.0001 |
| Other invertebrates | 9 | 0.156 | 0.008 |
| Other insects | 37 | 0.083 | 0.002 |
| Flowering plants | 30 | 0.157 | 0.0001 |
| **Fungi** | **17** | **−0.078** | **0.97, failed** |

![Shared shifts](../../archive/07_Figures_and_Visualizations/figure_E_shared_shift.png)

## What was checked

- **Two assemblies of one species** share no shift: −0.010, with 49% agreement over 12 pairs.
- **Two annotation sources** agree: shifts from NCBI predict shifts of other chromosomes from Ensembl (P = 0.0002).
- **A null that keeps the amount of change** and scrambles only where it happened gives about zero. All 15 sets exceed it.
- **No genes at all:** in mammal genome alignments, net length also agrees across chromosomes (0.217, P = 0.0001). That test had no pass rule in the plan, so it is supporting evidence.
- **A second program** in another language, with a different measure, finds 53.1% agreement over 180 pairs (P = 0.00005). Taken one group at a time it does not confirm birds, mammals, new reptiles or plants.

## Limits

- The effect is weakest in birds, where it vanishes without the chromosome ends.
- Nearly all moth and butterfly genomes come from one sequencing centre, so a technical effect cannot be excluded there.
- Regions broken by rearrangement cannot be followed.
- The cause is unknown. See [what failed](../../attempted/).

## What was known before

A genome often places heterochromatin alike on all its chromosomes (Heitz 1933 onward; [Guerra 2000](https://doi.org/10.1590/S1415-47572000000400049)). Repeats gather near the ends of moth chromosomes ([Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4)), and amplified regions in *Heliconius* are more frequent near ends ([Seixas et al. 2021](https://doi.org/10.1093/gbe/evab069)). We found no earlier test of whether differences between related species agree across chromosomes.

## Files

- Plans and outcomes: [lineages](../../archive/08_Independent_Validation/FROZEN_PLAN_LINEAGES.md), [other groups](../../archive/08_Independent_Validation/FROZEN_PLAN_OTHER.md), [plants](../../archive/08_Independent_Validation/FROZEN_PLAN_PLANTS.md), [coverage of every group](../../archive/08_Independent_Validation/COVERAGE_MATRIX.md).
- Scripts: [the shift](../../archive/06_Reproducible_Code/50_shift.py), [new lineages](../../archive/06_Reproducible_Code/88_lineages_test.py), [plants](../../archive/06_Reproducible_Code/70_plants_test.py), [amount-preserving null](../../archive/06_Reproducible_Code/160_amount_null.py).
- Tables: [coverage](../../archive/06_Reproducible_Code/tables/coverage_matrix.csv), [direction agreement](../../archive/06_Reproducible_Code/tables/sign_agreement.csv).

## Checking it

- `python verify.py` recomputes direction agreement and coordination for 11 of the 15 sets from the shift of every chromosome. It needs only Python 3.
- `sh recheck.sh` runs the second program on the raw gene positions. It needs Node and takes a few seconds.

verify.py uses shifts divided by their error, as in Table 2 of the paper. The coordination values above are precision-weighted, as in Table 1, so the two differ. For moths and butterflies they are 0.148 and 0.126.
