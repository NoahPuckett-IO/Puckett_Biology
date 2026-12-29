# Response to the second AI audit (bird DNA-loss result), 20 December 2026

The second audit was reported to us in summary; its code is not in this archive. It recomputed the frozen bird loss statistic as **0.04934, P = 0.00544** (100,000 simulations), found **51.96%** direction agreement against 50% (P ≈ 0.026), and noted that **no bird pair agrees on all 16 chromosomes**.

| Point | Our check | Result |
|---|---|---|
| Coordination | `142`, 10,000 sign flips | 0.0493, P = 0.0057: agrees |
| Direction agreement | same pairs, 20,000 simulations | 51.96%, P = 0.025: agrees |
| No unanimous pair | majority count per pair | median 10 of 16, maximum 13: agrees |
| Is no unanimity a problem? | one-factor model (`143`, `04_Mathematical_Theory/FACTOR_MODEL.md`) | Expected unanimous pairs at the fitted value: 0.01 of 26. Sheppard's formula predicts 51.6% agreement from 0.049. The data fit the model (P = 0.69) |
| Language | all documents searched | "in the same direction on all chromosomes", "on every chromosome" and similar removed or corrected (11 places). The frozen plan's own wording is unchanged, as frozen |

## Further attempts to falsify the bird loss result (exploratory, `142`, `145`–`147`)
| Attack | Result |
|---|---|
| Leave one pair out | 0.036 to 0.054 |
| Drop the 3 most influential pairs (parrots; quail–turkey; bee-eater–woodpecker) | 0.013, P = 0.23. **Fragile.** But the same trimming of sign-flipped data gives −0.024 (observed above it, P = 0.008); a model with heavy-tailed pair effects predicts a trimmed value of −0.004 |
| Leave one chromosome out | 0.037 to 0.063, all P ≤ 0.027 |
| Pairs near the reference (Galloanserae) removed | 0.037, P = 0.028 |
| Contribution against distance to chicken | ρ = −0.14, P = 0.50 |
| Other pseudocounts (0, 100, 2,000, 5,000); no pseudocount at ≥ 2 kb | 0.037–0.053, all P ≤ 0.027 |
| Windows covered ≥ 95% | 0.069, P = 0.011 |
| Positions shuffled within chromosomes (another null) | P = 0.01 |
| **End windows removed** | **0.001, P = 0.45. The signal lives in the end windows** |
| Window by window | Only the window at the high-coordinate end of each chicken chromosome carries it (0.085, P = 0.0001); also net length (0.110), gain (0.048) and fragmentation (0.093) |
| End-window loss against fragmentation, within pairs | r = 0.002, P = 0.97; with fragmentation removed 0.089, P = 0.0001 |

**Verdict.** The statistic is right and robust to the analysis choices tried. It is **weak (52%), concentrated in one terminal window, carried by a few pairs**, and assembly incompleteness at GC-rich bird chromosome ends remains a rival explanation that these data cannot exclude.
