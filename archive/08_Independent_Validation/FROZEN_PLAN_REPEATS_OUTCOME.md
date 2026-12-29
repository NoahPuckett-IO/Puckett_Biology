# Outcome of FROZEN_PLAN_REPEATS.md and its addendum

Opened 20 December 2026, 16:17 UTC, after all hashes were checked. Tables: `repeats_test.csv`, `repeats_modeler_test.csv`, `repeats_precision.csv`.

| | Prediction | `repeatMasker`, 15 pairs | `repeatModeler`, 11 pairs (decides) | Verdict |
|---|---|---|---|---|
| R1 | Repeat contrast goes with the size shift | r = 0.29, P = 0.21 | r = −0.25, P = 0.67 | **Failed** |
| R2 | Slope above 0, at most 1 | 0.40 (−0.53 to 1.13) | −0.57 (−1.77 to 1.34) | **Failed** |
| R3 | The same for young repeats | r = −0.01, P = 0.51 | r = −0.12, P = 0.60 | **Failed** |

**How much the failure says.** Estimated afterwards (`109_repeats_precision.py`): if repeats explained the *whole* shift, the first track would have passed R1 with a chance of about 74%, the second with about 36%. If they explained half, 33% and 15%. So a full explanation by recognisable repeats is unlikely but not excluded, and a partial one is open.

**What the data do show.** Repeats are denser at chromosome ends than in middles on average (32% against 25% of the sequence), as others have found. Pairs differ in that contrast by more than sampling error. Those differences do not follow the size shift.

**The addendum was wrong on one point.** It expected the second track to cover every genome. It lacked more of them than the first did, which is why the deciding test had fewer pairs.

**Losses.** Of 23 vertebrate pairs with an episode, 8 and 12 lacked data for at least one genome.
