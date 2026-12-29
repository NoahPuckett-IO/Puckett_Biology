# Tests that failed and claims that were withdrawn

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** Predictions that did not hold, explanations that did not work and claims that were taken back, listed so that nobody has to repeat them.

## Failed tests

Each prediction was written down and hashed before the test was run.

| Prediction | What happened |
|---|---|
| [The pattern holds in fungi](Fungi) | −0.078 over 17 pairs, P = 0.97. Fungal shifts are barely above noise, so power was low. |
| [DNA loss is the part that agrees](DNA-Loss) | Marginal in birds. In mammals the frozen test failed (corrected P = 0.065), and one pair supplies 96% of the signal. |
| Recent repeats explain which ends grew | P = 0.21 on one repeat track and 0.67 on the other. Power was 36 to 74%, so a partial role stays open. [Outcome](../archive/08_Independent_Validation/FROZEN_PLAN_REPEATS_OUTCOME.md) |
| Two global rates, of gain and of loss, act on one landscape | All three predictions failed (P = 0.15, 0.054, 0.45). [Outcome](../archive/08_Independent_Validation/FROZEN_PLAN_ALIGNMENTS_THEORY_OUTCOME.md) |
| Recombination drives both GC and length | Passed as written, but with a wrong null. P = 0.40 done properly, so it is counted as failed. [Outcome](../archive/08_Independent_Validation/FROZEN_PLAN_GC_OUTCOME.md) |
| Fused chromosomes follow their current position, in fishes and birds | Response 0.20 (−0.45 to 0.86), P = 0.27. It holds in moths, where it was found. |
| Both chromosome ends take part | Did not decide: Q = 0.45 (−0.12 to 0.92). Dense maps and moths favour both ends, sparse maps one. [Outcome](../archive/08_Independent_Validation/FROZEN_PLAN_TWO_ENDS_OUTCOME.md) |
| In plants, shifts toward the middle go with growth | ρ = −0.23, P = 0.11. |
| Fish chromosomes compensate for each other | Not repeated in new species. |

## Withdrawn claims

- **"Shifts come in episodes."** A [continuum](../findings/07-Continuum-Of-Shifts) fits better.
- **"39% of a shift is shared."** The value depends on the model. It is now given as a third to a half.
- **"No earlier work had the idea of one placement for a genome."** Cytologists described it for heterochromatin from 1933 onward.
- **"Variance among chromosomes follows a law with exponent 0.7."** Such laws [cannot be identified](../findings/08-Constant-Ratio-Laws) from these data.
- **"Large genome changes become increasingly genome-wide."** This was confounded with divergence time.
- **"The bird loss result survives removing contiguity (0.067)."** The adjustment raises the statistic for any covariate, so the number was withdrawn.
- **"Unknown bases in the rat genome explain the failed control."** The mouse pair drives it.

Every claim made in the project, with what became of it, is in the [claims ledger](../archive/CLAIMS_LEDGER.md). Mistakes in the methods, and how each was found, are in [limitations and withdrawn claims](../archive/00_FINAL/LIMITATIONS_AND_WITHDRAWN_CLAIMS.md).
