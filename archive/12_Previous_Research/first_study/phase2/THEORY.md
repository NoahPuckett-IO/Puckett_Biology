# Theory: why a constant ratio looks like a scaling law

## Setting
Two species are compared at n matched parts (chromosomes, or body measurements). Part i has changed by z_i, in natural logs. Write U for the mean of z_i and s² for their variance (n−1). Let V be the variance that the shared change has had time to build up: rate × divergence. V differs between pairs and is usually unknown.

**Null model (constant share).** Given V, the shared change is N(0, V), and each part adds its own independent N(0, ρV). ρ is the same for every pair. Absorbing the small ρ/n term into V, U | V ~ N(0, V). By the usual normal-sample result, s² is independent of U given V, with mean ρV.

## Result 1. The curve
E[s² | U=u] = ρ · E[V | U=u]. For any distribution G of V, with f the density of U,

**E[V | U=u] = (1/f(u)) ∫ᵤ^∞ t f(t) dt.**

*Proof.* For one normal density, ∫ᵤ^∞ t N(t;0,v) dt = v N(u;0,v). Average both sides over G: the left becomes ∫ᵤ^∞ t f(t) dt and the right ∫ v N(u;0,v) dG(v) = f(u) E[V|u]. ∎

This is the Stein kernel of f. The mathematics is known (Goldstein & Reinert 1997; Goldstein 2010). What we add is its use as a null curve in comparative biology. **The curve of specific variance against net change is fixed by the distribution of net change alone, up to ρ.** Measurement noise adds a constant floor τ.

## Result 2. Apparent exponents under an exactly constant ratio
| Divergence V among pairs | E[V given u] | Apparent exponent |
|---|---|---|
| All equal | v | 0 |
| Exponential, mean m | √(m/2)·\|u\| + m/2 | approaches 1 |
| Power-law tail, index α > 1 | (u² + 2β)/(2α−1) for inverse-gamma(α, β) | approaches 2 |

*Exponential case.* f is Laplace with scale b = √(m/2), so ∫ᵤ^∞ t f dt / f = b(u + b). *Inverse-gamma case.* V | u is inverse-gamma(α+½, β+u²/2), whose mean is (β+u²/2)/(α−½).

Any exponent from 0 to 2 is therefore compatible with a constant ratio. No particular value, and no difference between groups, shows anything about biology until the spread of divergence has been accounted for. Two groups with the same ρ, sampled with different mixes of young and old pairs, will show different exponents.

## Result 3. A test that does not need divergence times
Under the null, U²/s² is distributed as k·F(1, n−1), with k = 1/ρ, whatever V is, because V cancels. Departure in shape, or dependence of U²/s² on any covariate, rejects the null. A noise floor also causes departure. The argument is elementary; we found no earlier use of it for this purpose.

## Result 4. What a real departure looks like
Suppose relative size is pulled back towards a set point with strength α while mean size drifts freely. At branch length d between two species:

- shared: E[U²] = σ²d, with no limit;
- specific: E[s²] = 2γ(1 − e^(−αd)) + 2τ, which levels off at 2γ + 2τ;
- shared fraction C(d) = σ²d / (σ²d + E[s²]), which rises towards 1.

So under a set point concertedness is mainly a function of elapsed divergence, not of net change. It *emerges* when d is much larger than 1/α. It *disappears* when relative sizes drift freely (α → 0), when splits are recent compared with 1/α, or when error dominates s².

## What would prove this wrong
1. Specific variance that keeps growing in proportion to divergence in butterflies and moths beyond the branch lengths studied here.
2. A dataset with a constant share shown by dated divergences, but a curve against |U| that departs from Result 1.
3. Exponents that stay fixed within a group when the mix of young and old pairs is deliberately changed and Result 1 predicts a shift.
