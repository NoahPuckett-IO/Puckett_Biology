# Frozen plan: two dials on one landscape, or a landscape of one's own?

Frozen 20 December 2026, 19:52:20 UTC, as an addition to FROZEN_PLAN_ALIGNMENTS.md. 6 of 52 birds had been downloaded. None had been opened, and no summary of any bird existed.

## The theory
A species loses DNA at rate $L_s\lambda(x)$ and gains it at $G_s\gamma(x)$, where $x$ is closeness to the chromosome end. The profiles $\lambda,\gamma$ are the same in all species. Only the two dials $L_s, G_s$ differ, and they are inherited. Between sisters X and Y, per unit of time,

- change in size: $\Delta G\bar\gamma-\Delta L\bar\lambda$;
- change in placement: $a\,\Delta G-b\,\Delta L$, where $a,b$ are the position slopes of the two profiles.

If gain balances loss, size barely moves. Placement still moves, unless $a\bar\lambda=b\bar\gamma$. So this theory explains, with nothing else, why placement is shared by all chromosomes, inherited, graded, partly tied to size, and not the same thing as size.

The rival: **each lineage has its own landscape.** Where DNA is lost or gained moves, whatever the dials do.

## Tests (script `137_two_dials.py`)
| | Prediction of the two-dial theory | Passes if |
|---|---|---|
| **D1** | Dials read in the *middle* window of half of the chromosomes predict the net shift on the *other* half, in a pair left out of the fit | one-sided P < 0.05; null: the sign of the net shift is random per pair |
| **D2** | Loss rate rises toward the ends on average (b > 0). Expected from the link between recombination and loss in birds (Nam & Ellegren 2012), so not new | two-sided P < 0.05 and b > 0 |
| **D3** | The gain profile differs from the loss profile; needed for the theory to work | two-sided P < 0.05 |

## How to read them, with W2 and W3 of the main plan
| D1 | W2 or W3 | Conclusion |
|---|---|---|
| passes | both fail | two dials on one landscape are enough |
| fails | one passes | each lineage has its own landscape; the theory is wrong |
| passes | one passes | both happen |
| fails | both fail | neither explains it |

## Checked on synthetic data first
40 synthetic sets of 22 pairs each. Common landscape with different dials: D1 passed in 100%, W2 in 8% (it should pass in 5%). Own landscape with equal dials: D1 passed in 2%, W2 in 100%. A first version of D1 read the dials over all windows. It passed in **both** worlds, so it was replaced before freezing. It is still printed, marked "not a test".
