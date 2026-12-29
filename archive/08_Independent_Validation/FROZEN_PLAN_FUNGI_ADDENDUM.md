# Addendum to FROZEN_PLAN_FUNGI.md

20 December 2026, 17:42 UTC. Only counts of genes in reference fungi had been seen.

`116_components.py` splits the true shift of a chromosome (sampling noise removed) into a part shared by the genome and a part of its own. The shared part was 20% to 74% in 15 groups of animals and plants; their precision-weighted mean is computed in `117_share_calibration.py`.

| | Prediction | Passes if |
|---|---|---|
| U4 | In fungi the shared part of the true shift lies in the range seen so far | estimate between 0.15 and 0.75, **and** the 95% bootstrap interval excludes values below 0.02 |

Run with `fit(comp(F))` of `116_components.py` on `inputs/frames_fungi.pkl`, 400 bootstrap samples of pairs. Reported, not part of the Holm family.
