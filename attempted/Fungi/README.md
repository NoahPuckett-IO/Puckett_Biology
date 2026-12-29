# The pattern was not found in fungi

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** The frozen test in 17 pairs of fungi failed, so the claim in this repository is limited to animals and land plants.

## What happened

- Agreement across chromosomes was −0.078 (−0.125 to −0.024), with one-sided P = 0.97. The prediction was a positive value.
- Half of a genome did not predict the other half (r = −0.10).

## Is the negative value a result of its own?

Not on this evidence. We looked only after the test had failed.

- 15 of 17 pairs are negative, against 10.9 expected (P = 0.026).
- The two-sided P is 0.08 against two different nulls.
- No single pair drives it.

## Why the measure struggles here

- Fungi in the sample have few chromosomes (median 7) and few traceable regions on each (median 10).
- Frequent rearrangement breaks the gene neighbourhoods that the measure needs.
- Only 8.8% of fungal chromosomes have a shift larger than twice its error, against 8 to 48% in the other sets.
- Given shifts that small, power was about 26%.

A method based on whole-genome alignment would be a fairer test.

## Files

- [Plan](../../archive/08_Independent_Validation/FROZEN_PLAN_FUNGI.md), [addendum](../../archive/08_Independent_Validation/FROZEN_PLAN_FUNGI_ADDENDUM.md), [outcome and power](../../archive/08_Independent_Validation/FROZEN_PLAN_FUNGI_OUTCOME.md).
- Scripts: [test](../../archive/06_Reproducible_Code/115_fungi.py), [the exception examined](../../archive/06_Reproducible_Code/159_fungal_exception.py). Table: [test](../../archive/06_Reproducible_Code/tables/fungi_test.csv).

## Checking it

`python verify.py` recomputes the failed test from its 17 pairs.
