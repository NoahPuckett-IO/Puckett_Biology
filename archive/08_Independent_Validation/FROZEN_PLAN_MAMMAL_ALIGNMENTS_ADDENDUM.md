# Addendum to the frozen mammal alignment plan

Written 21 December 2026 (UTC), before any mammal test assembly was downloaded and before any mammal outcome was seen. The only mammal windows on disk are still the six same-species control assemblies (dog CanFam4/6, mouse Mm10/39, rat Rn6/7, hg38 chromosomes 1–12), as stated in the frozen plan. `inputs/nets_mammals/` does not exist.

The frozen plan (`FROZEN_PLAN_MAMMAL_ALIGNMENTS.md`) and its eight hashed files are **unchanged**. All eight hashes were checked against `FROZEN_PLAN_MAMMAL_ALIGNMENTS.sha256` on 20–21 December and matched. `150` and `151` will still be run exactly as frozen, and their output will be reported. This addendum adds corrections and extra gates. They come from the third audit (`00_NEXT_AUDIT/`, written by another AI system, ChatGPT) and from my own checks of it (`153`, `155`). Every corrected value is reported **beside** the frozen value, never in place of it.

## Why an addendum is needed

| Problem | Evidence (this project's own runs) | Source |
|---|---|---|
| `151` M2b and M6 bootstrap drop repeated pairs. It resamples pair IDs with replacement and then selects with `isin`, so a pair drawn twice counts once. | On synthetic data (14 pairs, 22 chromosomes, ρ 0.08), the true SD of the contrast is 0.069. The collapsed bootstrap SD is 0.048, which is 30% too small. With duplicates kept, the SD is 0.061. On the bird T−I contrast the 95% interval widens from 0.017–0.067 to 0.012–0.077. | audit; `153` §1 |
| A pure difference in loss *rate* can produce coordinated slopes. The 500-base pseudocount and position-dependent local totals turn it into slopes. | With a constant share per pair and the observed totals, the construction alone gives coordination 0.099, P 0.0001. A calibrated null that keeps the real totals and noise has a mean of 0.012–0.021, not 0. Against it, bird W2 (0.049) has P 0.033–0.073 with the pseudocount and 0.088 without it. | audit (partly); `153` §5, `155` |
| The M4 permutation reuses the tree weight h fitted on the observed trait. | On birds, refitting h in every permutation leaves W4 unchanged: r 0.576, null 95% 0.017, P 0.001. Mammals may differ. | audit; `155` |
| A control can "fail" through a degenerate scale. | The failed bird net control is driven by mouse (0.425, P 0.025). Mouse's median absolute net per window is **0** (birds 0.033), so its normalised shifts come from a handful of windows. My earlier explanation, which blamed rat, is withdrawn. | audit; `153` §4 |
| M2a pools both ends. | On birds, the high-coordinate end carries everything (0.072, P 0.0004). The low end gives 0.006, P 0.35. | audit; `153` §6 |

## Additions (A1–A10)

**A1. Corrected bootstrap.** M2b and M6 are recomputed with a pair bootstrap that keeps repeated pairs (`154_mammal_addendum.py after`, 20,000 draws, seed 2027). The frozen `151` value is printed and reported beside it. **The corrected value is the one interpreted.**

**A2. Holm.** As frozen: M1, M2a and M4 are Holm-adjusted together. `154` prints the raw and adjusted P beside each other. A primary test passes only if its adjusted P is below 0.05.

**A3. Completeness before opening** (`154 check`, run after `151 summarise` and before `151 open`):
- every selected assembly has both stage files;
- every planned window is present;
- a window missing from a file counts as a **missing request**, and a present window with no rows counts as a **valid empty alignment**;
- truncated windows are counted;
- no species appears twice among test pairs;
- mouse, rat and dog are not test species;
- every control is a same-species pair;
- pair rows match the selection;
- at least 10 usable test pairs and 3 usable control pairs for **both** M1 and M2a.

If any check fails, the test is not opened. The failure and the next eligible action are recorded instead. The audit's own `mammal_checks.py design` runs here too (A9).

**A4. Controls first.** The control results are read and reported before any test result. If `C loss` or `C terminal loss contrast` is missing, or has one-sided P < 0.05, **no mammalian loss claim is made** (M1, M2a, M2b, M2c, M6). M4 is not a loss claim and is still reported. As a secondary diagnostic, `154` prints each control pair's median |loss| and |net| beside the test pairs', so that a degenerate control like mouse can be recognised. **This diagnostic cannot rescue a failed control.**

**A5. Calibrated null (new gate).** A loss claim from M1 or M2a also needs P < 0.05 against the calibrated null of `155`:
- within each pair, shares lossX/(lossX+lossY) are permuted among windows in the same quintile of local total;
- 1,000 permutations, seed 2027;
- the frozen statistic is recomputed each time.

A test that passes Holm but fails this gate is reported as **"passes the frozen test; not distinguishable from a rate difference"**.

**A6. M4 sensitivity.** h is refitted in every permutation, with one permutation per draw shared by all splits (10 splits, 1,000 permutations). If the frozen M4 passes but the refitted P ≥ 0.05, M4 is reported as not robust.

**A7. Ends separately (secondary).** On matched chromosomes, the high-coordinate and low-coordinate end contrasts are reported separately. A pass of M2a alone is called terminal, not a gradient. A smooth-gradient reading needs M2c.

**A8. Power, restated.** Exact sign-flip simulations (`153` §3, 600 data sets, 22 chromosomes) give the following:

| True coordination | 14 pairs, P < 0.05 | 14 pairs, P < 0.05/3 | 18 pairs, P < 0.05 | 18 pairs, P < 0.05/3 |
|---|---|---|---|---|
| 0 (false positives) | 4.0% | 1.5% | 4.0% | 1.7% |
| 0.049 (bird loss) | 57% | 43% | 65% | 52% |
| 0.085 | 85% | 76% | 90% | 81% |
| 0.15 | 96% | 93% | 97% | 94% |

The calibrated gate (A5) lowers power further. So **a negative mammal result does not rule out an effect of bird size.** It is informative only against an effect of about 0.15 or more.

**A9. Two implementations.** The audit's `mammal_checks.py` (`design` before opening, `review` after) is run beside `154`. Neither is treated as authoritative. Where they disagree on whether a test passes or fails, the result is reported as **unresolved**, with both numbers.

**A10. Eligible download days.**
- The UCSC allowance is treated as a rolling 24 hours, which is stricter than a calendar day.
- Stage 1 starts no earlier than 24 hours after the last request of the bird download (about 20:53 UTC on 20 December 2026), that is, **not before 21:00 UTC on 21 December 2026**.
- Stage 2 starts no earlier than 24 hours after stage 1 ends.
- Requests are paced at one per second, with at most 4,500 in any 24 hours.
- No other route to these data is used.

## Run order

1. `150` (stage 1, chr1–12).
2. After 24 hours or more, `150` (stage 2, chr13–22).
3. `151 summarise`.
4. `154 check` and `python mammal_checks.py design`. Stop here if either is not eligible.
5. `151 open`.
6. `154 after`, then `mammal_checks.py review`.
7. Report: controls first, then the frozen table, then this addendum's table, then every failure.

## Files

`154_mammal_addendum.py` passes its synthetic self-test (`python 154_mammal_addendum.py selftest`). `155_pseudocount_null.py` and `153_verify_third_audit.py` hold the evidence above. Hashes are in `FROZEN_PLAN_MAMMAL_ALIGNMENTS_ADDENDUM.sha256`.
