# DNA loss is not shown to be the part that agrees

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** Alignments that separate lost DNA from gained DNA gave a borderline result in birds, and a frozen test in mammals failed.

## The question

[Finding 1](../../findings/01-Shared-Shift) uses net change in length. Net change mixes DNA that was gained with DNA that was lost. Does the *lost* part alone agree across chromosomes?

## Birds: marginal

- 26 pairs of bird species aligned to chicken gave an agreement of 0.049. It passed its frozen test (P = 0.0057), with a clean control.
- We then found that a plain difference in the *rate* of loss can produce such a value, through the small constant added before taking logs. Against a null that allows for this, P is 0.03 to 0.09.
- The signal sits at one end of the chicken chromosomes, and the top three pairs supply 77% of it.

## Mammals: failed

The plan, the correction for three tests and an addendum were hashed before any mammal data were downloaded.

| Primary test, 11 pairs | Value | Raw P | Corrected P |
|---|---|---|---|
| Loss agrees across chromosomes | 0.051 | 0.022 | 0.065 |
| Terminal loss contrast | 0.067 | 0.024 | 0.065 |
| Alignment index is inherited | 0.048 | 0.038 | 0.065 |

The raw values are below 0.05. The correction was fixed in advance, so all three count as failed. Horse and pig supply 96% of the loss signal; without that pair the value is 0.002.

![Bird loss against calibrated nulls](../../archive/07_Figures_and_Visualizations/figure_J_final_attacks.png)

## What it does and does not mean

- We do not claim that loss is what moves.
- The mammal test was small. An effect as large as the one in birds is not excluded.
- Net length in the same alignments does agree across chromosomes (0.217, P = 0.0001), which supports finding 1 without using genes.

## Files

- Mammals: [plan](../../archive/08_Independent_Validation/FROZEN_PLAN_MAMMAL_ALIGNMENTS.md), [addendum](../../archive/08_Independent_Validation/FROZEN_PLAN_MAMMAL_ALIGNMENTS_ADDENDUM.md), [outcome](../../archive/08_Independent_Validation/MAMMAL_OUTCOME.md), [script](../../archive/06_Reproducible_Code/151_mammal_nets_test.py), [table](../../archive/06_Reproducible_Code/tables/mammal_test.csv).
- Birds: [plan](../../archive/08_Independent_Validation/FROZEN_PLAN_ALIGNMENTS.md), [outcome](../../archive/08_Independent_Validation/FROZEN_PLAN_ALIGNMENTS_OUTCOME.md), [corrections](../../archive/08_Independent_Validation/FROZEN_PLAN_ALIGNMENTS_OUTCOME_ADDENDUM.md), [calibrated null](../../archive/06_Reproducible_Code/155_pseudocount_null.py).

## Checking it

`python verify.py` recomputes the loss and net-length tests in birds and mammals from the stored alignment windows, controls included.
