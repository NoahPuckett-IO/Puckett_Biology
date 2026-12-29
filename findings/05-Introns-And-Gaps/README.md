# Introns and the gaps between genes shift together

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** In vertebrates, when the gaps between genes shift toward the ends of some chromosomes, the genes on other chromosomes tend to lengthen toward the ends too.

**Status.** Supported in vertebrates only. The frozen repeat passed narrowly.

## The result

- Over 251 species pairs, the shift in gene length on some chromosomes and the shift in gap length on others correlate at ρ = 0.46 (P < 0.0001).
- The frozen repeat in sharks, reptiles and amphibians gave P = 0.045.
- Gene length here is mostly intron. Comparing different chromosomes rules out shared local effects.

## Why it is useful

If the shift were an error in where genes are annotated, gaps and genes would trade length with each other. They move the same way.

## Limits

- The frozen pass is narrow.
- It is absent in sharks taken alone, in insects and in plants.
- That intron length follows genome size is already known. The link across chromosomes is the part we did not find reported.

## Files

- Plan: [lineages, prediction L5](../../archive/08_Independent_Validation/FROZEN_PLAN_LINEAGES.md), [outcome](../../archive/08_Independent_Validation/FROZEN_PLAN_LINEAGES_OUTCOME.md).
- Script: [gene bodies](../../archive/06_Reproducible_Code/81_gene_bodies.py). Table: [by group](../../archive/06_Reproducible_Code/tables/gene_bodies.csv).
