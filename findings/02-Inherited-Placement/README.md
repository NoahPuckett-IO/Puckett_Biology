# Where a genome keeps its DNA is an inherited trait

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** Give each species one number for how much DNA it keeps near chromosome ends, and that number runs in families: relatives predict it even when they share no species, gene or chromosome with the species being predicted.

**Status.** Replicated in new species under a plan frozen in advance. No other people have replicated it.

## The measure

The **placement index** of a species is the slope, over its whole genome, of relative region length on closeness to the chromosome end, holding region length constant.

## The result

- **One genome, one number.** Half of the chromosomes predict the other half: r = 0.91 in moths and butterflies, and 0.74 to 0.90 in fishes, birds and mammals.
- **It follows the tree.** Gradual change along published species trees beats no inheritance by 42 to 186 AIC units in all seven sets that have trees.
- **It predicts new species.** The deciding test was frozen first. Predictor and target shared no species, gene or chromosome.

| Frozen test | r | P, corrected |
|---|---|---|
| Fishes | 0.74 | 0.006 |
| Birds | 0.67 | 0.007 |
| Mammals | 0.60 | 0.006 |

![Inherited placement](../../archive/07_Figures_and_Visualizations/figure_F_inherited_placement.png)

## Is it only genome size?

Partly in birds, and probably not elsewhere. This part is exploratory.

- Within data sets, inheritance remains after removing region length, chromosome number and contig length in six of seven sets. It fails in the second bird set (P = 0.38).
- Across data sets the answer depends on the method. Partial correlation gives P = 0.003 to 0.03. Removing size before predicting gives P = 0.06 to 0.22.

## Limits

- An index made from genome alignments, without genes, is inherited in birds (r = 0.61). In mammals the same frozen test **failed** (corrected P = 0.065), although the index there still matches the gene-based one (r = 0.80).
- The second program confirms inheritance pooled over all groups (P = 0.001), and one group at a time only in moths and other insects.
- The tests take the published trees as given.

## Files

- Plan and outcome: [strict test](../../archive/08_Independent_Validation/FROZEN_PLAN_CROSS_SET_STRICT.md), [outcome](../../archive/08_Independent_Validation/FROZEN_PLAN_CROSS_SET_OUTCOME.md). An [earlier version](../../archive/08_Independent_Validation/FROZEN_PLAN_CROSS_SET.md) passed but had a design flaw: the genes differed but lay on the same chromosomes.
- Scripts: [index on trees](../../archive/06_Reproducible_Code/112_trait.py), [strict prediction](../../archive/06_Reproducible_Code/119_cross_set_strict.py), [size as a rival](../../archive/06_Reproducible_Code/124_inheritance_beyond_size.py), [sequencing centre as a rival](../../archive/06_Reproducible_Code/126_batches.py).
- Tables: [strict test](../../archive/06_Reproducible_Code/tables/cross_set_strict.csv), [index per species](../../archive/06_Reproducible_Code/tables/trait_species.csv).

## Checking it

`python verify.py` recomputes both sets of correlations from species-level tables. It needs only Python 3. The stored splits of the frozen test come from a second run, which gives 0.71, 0.70 and 0.60.
