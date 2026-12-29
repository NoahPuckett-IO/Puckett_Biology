# Why proportions stay stable without control

Let a chromosome hold n regions with weights w_i (shares of its length, summing to 1) and relative size changes x_i. Its own relative change is X = Σ w_i x_i, to first order.

**Variance ratio.** Split Var(X) = Σ_ij w_i w_j Cov(x_i, x_j) into pairs closer than a distance h (including i = j) and pairs further apart:

VR = Var(X) / Σ_{|i−j| ≤ h} w_i w_j Cov(x_i, x_j).

- Purely local change: VR = 1.
- Regulation of the total: X is held back while the local terms are not, so distant covariances are negative and VR < 1. With perfect control, VR = 0.
- A chromosome-wide driver: distant covariances are positive and VR > 1.

**Averaging.** If each x_i has variance σ² and change is shared over a length ℓ, a chromosome of length L holds about L/ℓ independent pieces, so Var(X) ≈ σ² ℓ/L. Proportions are stable whenever chromosomes are much longer than ℓ. Control is not required.

**Inheriting a set point.** If every region follows an Ornstein–Uhlenbeck process with the same rate α, so does any weighted sum, with the same α. A half-life that is similar at all scales is what a *local* set point predicts. If only whole chromosomes were held in place, reversion would appear at chromosome scale and not in single regions.

VR compares variances in the same data, so it does not depend on divergence times. Species share ancestry, which adds noise to each covariance but does not bias the average; simulations on the real trees gave median VR of 1.01 to 1.04 under purely local change.
