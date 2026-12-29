# Size change is mostly local

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** When a genome grows or shrinks relative to a relative, neighbouring regions change together, and the link fades within about 1% of the genome.

**Status.** Supported. The locality test was frozen and repeated in new species of fishes, birds and mammals.

## The result

- The correlation of size change between neighbouring regions is 0.20 to 0.51, depending on the group.
- Beyond about 1% of the genome's length, little of it remains.
- Whole chromosomes are therefore a poor unit for studying size change. The [shared shift](../01-Shared-Shift) is the part that does cross chromosomes.

![Local sharing](../../archive/07_Figures_and_Visualizations/figure_A_local_not_chromosomal.png)

## Limits

- One implementation only.
- Only conserved regions are measured.
- Birds and lizards keep a small chromosome-wide part.
- That rates of change covary between nearby regions was already known ([Hardison et al. 2003](https://doi.org/10.1101/gr.844103)), so this is an extension.

## Files

- Plans: [first groups](../../archive/08_Independent_Validation/FROZEN_PLAN_REGIONS.md), [new species](../../archive/08_Independent_Validation/FROZEN_PLAN_NEW_SPECIES.md). In the first plan V1 and V4 failed, and in the second N2 and N6 failed.
- Script: [coherence](../../archive/06_Reproducible_Code/06_coherence.py). Table: [by distance, new species](../../archive/06_Reproducible_Code/tables/coherence_curve_birds_new_fishes_new_mammals_new.csv).
