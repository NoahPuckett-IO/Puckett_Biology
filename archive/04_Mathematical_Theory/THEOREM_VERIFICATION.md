# Verification of the theorems

Each proof was re-derived line by line, and its claims were tested by a second numerical route that shares no code with the first.

| Statement | Re-derivation | First check (`14_theorem_checks.py`) | Second, independent check (`63_theorem_independent.py`) | Status |
|---|---|---|---|---|
| Theorem 1, which curves are possible | Holds. Uses only integration by parts and Bernstein's theorem | Mixture fitted by non-negative least squares | Mixing law built by Laplace inversion; 1.5 million draws; curve recovered by regression. Median error 0.3% or less, largest single-bin error 1.3% (d = 1) | **Holds** |
| Corollary 2, 0 ≤ p ≤ 2 | Holds. Composition of Bernstein functions; divergence of ∫t/m exactly when p ≤ 2 | p from 0.5 to 2 within 6%; p = 2.5 and 3 miss by 85% or more | p = 1, 1.25, 1.5, 1.75 by simulation; p = 2 in closed form to 4×10⁻¹⁰; for p = 2.5 and 3, H(∞) = 0.027 and 0.102, not 0 | **Holds** |
| Proposition 3, monotone; local slopes | Holds | Identity confirmed; slope 4.95 | – | **Holds** |
| Theorem 4, ratio–total test | Holds. Standard gamma–beta independence, conditionally on V, then averaged | Beta law and independence | Again with d = 1, 2 and 5. Two of the six small-sample rank tests gave p = 0.04 and 0.01; with 6 million draws all three correlations were below 0.001 (p = 0.08, 0.63, 0.82) | **Holds** |
| Theorem 5, any dimension | New. Proved above | – | d = 3: median error 0.3% or less, largest single-bin error 12%, in the sparse tail | **Holds** |
| Proposition 6, ratio hidden | New. Proved from the Bernstein-function characterisation | – | `90_unknown_ratio.py`. The same curve rebuilt with ratios 0.4, 1 and 3: median error 0.14% or less for p = 1, and for p = 1.5 with ratios 1 and 3. Two-age counterexample confirmed (smallest signed difference −1×10⁻⁴ at ratio ½, none negative at 1 and 2) | **Holds** |

**A check that did not work.** For p = 1.5 with ratio 0.4, double-precision inversion recovered only 89% of the mixing law, and the curve missed by 13%. That setting rests on the proof alone.

**Limits of the checks.** Below p = 1 the inversion is numerically unstable near zero, so the second route does not cover it. Those cases rest on the proof and on the first route. No proof assistant was used, and no outside mathematician has read the proofs.

**Edge case.** For d > 2 and p = 2 a proper mixing law exists only if d < 2 + 1/c. The one-dimensional statements are not affected.
