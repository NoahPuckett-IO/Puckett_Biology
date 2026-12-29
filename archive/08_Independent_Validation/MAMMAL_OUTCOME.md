# Outcome of the frozen mammal alignment test

Opened 22 December 2026, 22:00:53 UTC, after both download stages, with all 13 frozen and addendum hashes verified.

## Verdict
**The test failed.** The controls are clean, but none of the three primary predictions passes after the Holm correction fixed in advance (all adjusted P = 0.065). Follow-ups show that one pair (horse–pig) supplies 96% of the loss signal; without it the value is 0.002 (P = 0.41). **There is no support in mammals for the claim that DNA loss agrees in placement across chromosomes.** Because power was low, a small effect is not ruled out.

## Completeness (`154 check`, `mammal_checks.py design`)
Both said eligible. 28 assemblies, 110 windows each, none missing, none truncated; 9 windows per assembly (7 in gorilla) are valid empty alignments. Usable pairs: 11 test, 3 control (minimum 10 and 3). Requests: 1,321 on 21 December and 1,400 on 22 December.

## Controls (read first)
| Control | Value | P | Result |
|---|---|---|---|
| Loss | −0.008 | 0.49 | Clean |
| Terminal loss contrast | −0.058 | 0.87 | Clean |
| Net length | 0.001 | 0.39 | Clean |
| Gain | −0.001 | 0.42 | Clean |

Mouse Mm10/Mm39 is again degenerate (median loss and net difference 0), so in effect two pairs carry the controls. In the bird plan the net control failed on chromosomes 1–12 of these same assemblies. That failure stays on record.

## Primary tests
| Test | Value (95% interval) | Frozen P | Holm P | Calibrated null P (A5) | Result |
|---|---|---|---|---|---|
| M1 loss agreement | 0.051 (−0.013 to 0.161) | 0.022 | 0.065 | 0.039 | **Fail** |
| M2a terminal loss contrast | 0.067 (−0.035 to 0.220) | 0.024 | 0.065 | 0.035 | **Fail** |
| M4 inheritance across chromosome halves | r = 0.048 | 0.038 | 0.065 | – ; tree weight refitted: r = 0.20, P = 0.059 | **Fail** |

The raw P values are below 0.05 and the calibrated null is passed. That does not count: the correction was fixed before any mammal was seen.

## Secondary tests, frozen and corrected
| Test | Frozen (`151`) | Corrected (`154`) | Audit's code | Result |
|---|---|---|---|---|
| M2b terminal exceeds interior | 0.045, P 0.23 | 0.045 (−0.042 to 0.165), P 0.22 | 0.045 (−0.042 to 0.166), P 0.22 | Fail |
| M2c interior contrast | 0.021, P 0.23 | – | – | Fail |
| M6 larger exceed smaller chromosomes | −0.023, P 0.58 | −0.023 (−0.251 to 0.204), P 0.58 | −0.023, P 0.58 | Fail |
| M5 alignment index against gene-based index | r = 0.80, 19 species, P 0.0002 | – | – | **Pass** |
| M3 net length (reported, no pass rule) | 0.217 (0.090 to 0.357), P 0.0001 | – | – | Positive, control clean |
| Gain (reported) | 0.087, P 0.0008 | – | – | Positive |
| Ends separately | – | high end 0.084, P 0.009; low end 0.034, P 0.12 | – | Descriptive |

The two implementations agree on every pass and fail.

## Follow-ups after opening (`162`, exploratory; they cannot change the verdict)
- **One pair carries the loss signal.** Leaving out horse–pig gives 0.002, P 0.41. Without the great-ape pairs (promised in the plan): 0.063, P 0.014, still carried by horse–pig.
- **Net length does not depend on one pair.** Leave-one-out range 0.171–0.244 (all P ≤ 0.0003); without great apes 0.248; 8 of 11 pairs positive; 61% of chromosome pairs go the same way. Against a null that scrambles window positions within each pair, P = 0.001 (null 95th percentile 0.038).
- **Assembly (promised in the plan).** Unknown bases differ in a way shared across chromosomes (0.136, P 0.0002). The net, loss and gain shifts of the pairs do not significantly follow unknown bases or fragmentation (|r| ≤ 0.56, all P ≥ 0.14), but with 11 pairs that check is weak.
- **M5 with relatives not counted twice** (differences within 8 pairs): r = 0.73, P = 0.11. The size holds; the significance does not.
- **M4 is unstable.** Over 400 random splits r averages 0.18, with SD 0.36 for a single split. The two versions differ (0.05 and 0.20) because of the splits drawn. One half of a genome does predict the other (r = 0.93); prediction from relatives is weak with 22 species.

## What it means
1. **Loss:** not supported. Birds marginal; mammals failed. The frozen plan's reading applies: "No support for generality." The upper limit (0.161) is far above 0.03, so an effect of bird size is not excluded. Power was below the 57% computed for 14 pairs.
2. **Agreement across chromosomes, without genes:** net length agrees across chromosomes in mammals, with clean controls. This supports finding 1 from data that use no gene annotation. It had no pass rule in the plan, so it is supporting evidence, not a frozen confirmation.
3. **Inheritance:** the gene-free index is not shown to be inherited in mammals. The gene-based result there (frozen, r = 0.60) stands separately.
