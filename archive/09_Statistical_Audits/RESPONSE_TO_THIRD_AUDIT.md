# Response to the third audit

**The audit.** It arrived in `00_NEXT_AUDIT/`, written by another AI system (ChatGPT, per its `PROVENANCE.txt`). Its files hash-check against its own `SHA256SUMS.txt`. Its three scripts (`bird_check.py`, `power_sensitivity.py`, `mammal_checks.py`) were read before running. They were then run isolated (`python -I`) on a scratch copy of this archive. Every output matched the audit's own output files, apart from Windows line endings.

**My response.** I then checked each claim with my own code, written without the audit's code:
- `153_verify_third_audit.py` → `tables/third_audit_verification.csv`
- `155_pseudocount_null.py` → `tables/pseudocount_null.csv`
- `157_gc_windows.py` → `tables/gc_windows.csv`

Neither the audit nor this response is treated as an authority. Where the two disagree, both numbers are given.

## Point by point

| # | Audit's claim | My check | Verdict |
|---|---|---|---|
| 1 | `151` M2b and M6 bootstraps collapse repeated pairs (`isin` on IDs drawn with replacement) | Confirmed by reading `151` lines 24–25 and 48. Synthetic data (14 pairs, 22 chromosomes, ρ 0.08, heavy tails): true SD 0.069; collapsed bootstrap 0.048; with repeats kept 0.061. On the bird T−I contrast, the 95% interval widens from 0.017–0.067 to 0.012–0.077 (tail P 0.0008 → 0.003) | **Agree.** The defect understates uncertainty by about 30%. Fixed in `154` under the addendum. `151` is left unchanged and still reported |
| 2 | Holm over M1, M2a, M4 | My implementation matches a brute-force step-down on 5,000 random triples. Example (0.03, 0.001, 0.02) → (0.04, 0.003, 0.04) | **Agree.** The frozen plan already required Holm. Raw and adjusted P are now printed side by side |
| 3 | Power at bird size (ρ 0.049): 59% / 65% (14 / 18 pairs, P < 0.05); 44% / 50% at P < 0.05/3 | Exact sign-flip tests, 600 data sets: 57% / 65%; 43% / 52%. False positives 4.0% (1.5–1.7% at 0.05/3) | **Agree** within Monte Carlo error. **A negative mammal result will be inconclusive about a bird-sized effect** |
| 4 | The failed bird net control is driven by mouse (0.425), not rat (−0.087) | Confirmed: mouse 0.425 (P 0.025), dog 0.079 (P 0.18), rat −0.087 (P 0.73). **Extension:** mouse's median absolute net per window is exactly 0 (dog 0.003, rat 0.015, birds 0.033), so its normalised shifts come from a handful of non-zero windows. All three loss controls are clean (−0.014, −0.074, −0.089) | **Agree.** My earlier explanation, which blamed rat and unknown bases, is **withdrawn**. The net control remains failed; the scale diagnostic explains it but does not rescue it |
| 5 | Pseudocount distortion is real but partial. Subtracting the constructed constant-share log ratio leaves 0.036, P ≈ 0.026 | A pure rate difference (constant share, observed totals, no noise) produces coordination **0.099**, P 0.0001, which is larger than observed. The audit's Beta-split null with κ from moments gives null mean 0.008, 95% 0.039, P 0.012. My stricter null permutes each pair's shares among windows in the same quintile of local total. It keeps the real noise, totals and rate difference, and destroys only the share–position link. Its null mean is **0.015**, 95% 0.046, **P 0.035**. With 3 strata P is 0.033; with 10, P 0.073. Without the pseudocount (windows lost in both): 0.037 against null mean 0.011, P 0.088 | **Partly disagree.** The audit understates the artefact. Against a null that keeps the data's own noise, **bird W2 is marginal (P 0.03–0.09)**. The frozen P 0.0057 tested against a null centred on zero, which this mechanism does not satisfy |
| 6 | Matched ends: high-coordinate end 0.072, low end 0.008 | 0.0717 (P 0.0004) and 0.0057 (P 0.35) on matched chromosomes | **Agree.** The bird signal is a one-end phenomenon |
| 7 | Trimming the top three pairs inside the null: 0.0128, P ≈ 0.009 | Reproduced (audit script) | **Agree.** The statistic is robust to trimming, but it is carried by few pairs (the top three give 77% of the sum) |
| 8 | M4 permutations reuse the fitted h | On birds, refitting h in every permutation: r 0.576, null 95% 0.017, P 0.001 | **Agree** that it should be checked. Bird W4 is unaffected; the check is added for mammals |
| 9 | Without zebra finch and Anna's hummingbird pairs: 0.0445, P ≈ 0.012 | Reproduced | Agree |

## Where I challenge the audit

1. **It frames the frozen P = 0.0057 as the headline to keep.** Keeping a frozen result on the record is right. Calling it the evidence is not, once its null is known to be miscentred. I now report the bird loss result as **"passes the frozen test; marginal against a calibrated null"**.
2. **Its pseudocount correction subtracts one constructed series.** That removes the expected value but not the extra variance the mechanism adds. A permutation null keeps both.
3. **Its "if either loss control fails, make no claim" rule is right, but it does not cover the reverse case.** A control can pass because its scale is degenerate. I add the scale diagnostic as a secondary output (addendum A4).
4. **Its scripts reproduce exactly but share our code.** `bird_check.py` imports this archive's tables. Agreement between us is therefore **computational reproducibility, not independent replication**.

## What changed in the archive

- New hashed addendum: `08_Independent_Validation/FROZEN_PLAN_MAMMAL_ALIGNMENTS_ADDENDUM.md`, with `.sha256` covering `153`, `154`, `155` and the audit's `mammal_checks.py`. It was written before any mammal test assembly was downloaded. The frozen plan and its eight hashed files are untouched.
- Bird loss (finding 18) moves from level 2 to **1**. Its wording is now "marginal against a calibrated null; one end; few pairs" (ledgers).
- The rat explanation of the net control failure is withdrawn (`11_Failed_and_Withdrawn_Claims`).
- The broad placement finding (finding 1, gene-based, 15 sets) **does not depend** on the pseudocount issue: it uses gene positions, not loss counts. It is reported separately from the bird loss inference everywhere.
