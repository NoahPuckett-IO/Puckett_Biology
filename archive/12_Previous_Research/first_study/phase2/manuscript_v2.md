# An apparent scaling law of chromosome evolution is largely a by-product of unequal divergence

*Second version, 19 December 2026. Analysis and text by Claude (Anthropic). Not peer reviewed. Replaces the version of 18 December, one of whose main conclusions is withdrawn here.*

## Abstract

When genomes change in size, how much of the change is shared by all chromosomes? Our first study of eukaryotic genomes reported that chromosome-specific variance rises with genome-wide change with an exponent near 0.7, and concluded that large genome-size differences become increasingly genome-wide. **That inference was wrong.** If shared and specific change keep an exactly constant ratio, but species pairs differ in how long they have diverged, the fitted exponent can fall anywhere between 0 and 2. The curve is fixed by the distribution of net change alone, through an identity already known in probability theory.

An independent re-analysis agrees. Exponents depend on the fitting method and outlier rule, and differences between plants, fungi, insects and vertebrates do not repeat between two halves of the data (mean rank correlation −0.27). A two-constant theory predicts unseen families about as well as a free power law. In 9,535 pairs of bird species measured for body shape, data never used before, the same "law" appears with exponent 1.07, although dated divergences show no detectable departure from a constant ratio.

One biological signal survives in butterflies and moths. Relative chromosome sizes diverge quickly and then level off, while mean chromosome size keeps drifting. A set-point model beats free drift by 253 AIC units, against at most 154 in 40 hostile simulations. It is not yet a general rule: our frozen test in birds failed, and a test on new Lepidoptera could not tell the models apart.

## What was wrong, in one paragraph

For each species pair, let U be the mean log change of its chromosomes and s² the variance among them. Pairs that split long ago have had time to build up both. Choosing pairs with a large |U| therefore also chooses older or faster-evolving pairs, which have a larger s² too. How steeply s² rises with |U| depends on how unequal the pairs' divergence is, not on how chromosomes evolve. The first study compared the exponent with 2, the value for "a fixed fraction of growth". That is the right benchmark only in an extreme case.

## Results

### 1. A constant ratio produces any exponent from 0 to 2

![Theory and bird data](fig4_artefact.png)

**Figure 4. Scaling without a law.** **a**, Expected variance among parts when the ratio of specific to shared change is exactly constant, for four spreads of divergence among pairs. **b**, Variance among six body measurements in bird species pairs, in twelve equal-count bins (bars: 95% intervals), with the constant-ratio theory. Species can recur across the within-genus, family and order sets. Data: AVONET.

With V the unknown amount of divergence and f the distribution of U:

**E[s² | U=u] = τ + ρ · (1/f(u)) ∫ᵤ^∞ t f(t) dt**

Here ρ is the constant ratio and τ is measurement error. Equal divergence gives exponent 0, an exponential spread approaches 1, and a heavy-tailed spread approaches 2. `THEORY.md` gives the derivation.

We then simulated constant-ratio evolution on the real karyotypes, including the matching of chromosomes by size. Fitted exponents were 1.01 (0.71–1.35), overlapping the observed 0.66 (0.52–0.83).

### 2. The exponent is fragile, and group differences do not repeat

![Audit of the exponent](fig5_audit.png)

**Figure 5. Independent audit.** **a**, Exponent under different definitions and fitting choices (median and central 95% of 60 random pairings). **b**, Robust exponents by group (median and central 80% of 10 pairings).

- **Outlier rule.** Dropping pairs with s² above 0.25 moved the confirmation-half exponent from 1.56 to 0.65. The first study used that rule, and it matters.
- **Definition.** Using total genome length instead of the mean log change gave 3.3 in one half and 0.5 in the other.
- **Single groups.** Leaving out any one genus moved a baseline of 0.58 by at most 0.10, and any one family by at most 0.12. No single clade drives the result.
- **Groups.** The variation among six group exponents was borderline in the exploration half (median P = 0.05) and absent in the confirmation half (median P = 0.63, I² = 0). Their ranking did not repeat (mean correlation −0.27).
- **Prediction of unseen families** (mean deviance, lower is better): constant 2.29, common exponent 2.12, separate exponents 2.11, partial pooling 2.12, constant-ratio theory 2.09. The theory does at least as well with one constant fewer. These margins are small.

The exploratory values of 0.70 for plants up to 2.11 for other insects are therefore **not evidence of distinct scaling regimes**.

### 3. A test that needs no divergence times

Under a constant ratio, U²/s² follows a scaled F distribution whatever the divergence. Its shape was not rejected in Lepidoptera (P = 0.28), vertebrates pooled (0.41), mammals (0.88), birds (0.51) or fishes (0.44). With 30–148 pairs, this test can only detect large departures. In Lepidoptera the ratio did rise weakly with branch length (rank correlation 0.22, P = 0.04), as section 5 would predict.

### 4. External tests, frozen before the outcomes were seen

| Test | Question | Outcome |
|---|---|---|
| X1a | Does the theory predict the exponent in six ways of sampling bird-body pairs? | **Failed.** 3 of 6 inside the predicted range; 5 were required |
| X1b | Does it predict unseen families as well as a power law? | **Passed.** 1.021 against 1.020, and 1.585 against 1.593 |
| X1c | Is the ratio constant through time in bird bodies? | **Not rejected.** Exponents 0.90 and 0.82; difference 0.07 (−0.01 to 0.16) |
| X2 | Do bird chromosomes have set points? | **Failed.** AIC gain 8.3; more than 10 was required |
| X3 | Does specific variance lag behind shared variance in mammal and bird chromosomes? | **Not supported.** Difference −0.06 (−0.29 to 0.25) |
| X4 | Is there a set point in Lepidoptera absent from the source study? | **Uninformative.** Passed on paper (119 against 103), but only 5% of true set-point simulations would pass |

X1 is external replication of the statistical argument in different data. X2 reuses some species from the first study, and X3 reuses pairs, so neither is fully independent.

X1a shows the theory's limit. It gives the form of the curve well, but the predicted exponent was too low in one design and too high in two. Real divergence is not exactly Gaussian with one ratio.

### 5. What survives: relative chromosome size levels off in butterflies and moths

![Set point test](fig6_setpoint.png)

**Figure 6. Evidence for a set point.** **a**, Variance of relative chromosome size between species against branch length, with fitted models (179 species, 29 autosomes). **b**, Support for the set-point model in the real data and in 40 free-drift simulations with very uneven branch rates and correlated chromosomes. **c**, The same quantity in 50 bird species.

This analysis uses known divergence, so the artefact above does not apply.

- In 89 independent pairs, shared variance grew as divergence^0.91 (0.54–1.40) and specific variance as divergence^0.13 (−0.15 to 0.53). The difference was 0.78 (0.41–1.17).
- The shared fraction rose from 0.88 in the youngest third of pairs to 0.97 in the oldest.
- On the whole tree, the set-point model beat free drift by 253 AIC units and white noise by 1,361. Half of a deviation is lost within 0.057 branch-length units, against about 1 unit between the most distant species.
- The result held with outliers capped (231), without species that have outlying chromosomes (198), in random halves (113 and 193), with altered branch lengths (297), and without any one of the eight largest families (164–265).
- Mean chromosome size showed only weak pull (4 AIC units).

The levelling is not perfect. The few deepest comparisons lie above the set-point curve, though far below free drift.

Two readings fit equally well: active restoring forces, or faster recent change along all lineages. We cannot separate them here. [Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4) already observed that proportional lengths are broadly conserved. What we add is the rate, the comparison with drift and the hostile null.

### 6. The repeat result is weaker than first reported

The first study found that repeat-rich chromosomes do not grow faster: κ = 0.09 (−0.24 to 0.44). With repeat density and growth measured in different genera, κ = 0.23 (−0.55 to 0.86). Purely local copying (κ = 1) is still outside the interval, but narrowly.

## Novelty and priority

| Item | Status |
|---|---|
| The identity behind Figure 4 | **Known mathematics**: [Goldstein & Reinert 1997](https://doi.org/10.1214/aoap/1043862419) and [Goldstein 2010](https://doi.org/10.1214/10-AOP527), neither read in full |
| Scaling patterns created by sampling or by noise | **Known in related settings**: evolutionary rates against time ([Harmon et al. 2021](https://doi.org/10.1146/annurev-ecolsys-011921-023644); [O'Meara & Beaulieu 2024](https://doi.org/10.1371/journal.pcbi.1012458)), and Taylor's law ([Cohen & Xu 2015](https://doi.org/10.1073/pnas.1503824112)); none read in full. Rate–time scaling itself is disputed ([Hansen 2024](https://doi.org/10.1093/jeb/voae071), not read in full) |
| The identity as a null curve for variance among parts against net change, with unequal divergence as the cause | **Apparently new.** Our searches found no earlier use |
| The ratio test that needs no divergence times | **Apparently new in this use**; elementary |
| Conserved relative chromosome size in Lepidoptera | **Known qualitatively** (Wright et al. 2024); apparently new as a fitted set point |
| Roughly proportional scaling of chromosome size | **Known**: [Li et al. 2011](https://doi.org/10.1093/molbev/msr011) |

"Apparently new" means not found in a finite search.

## Methods in brief

**Audit.** New code that imports nothing from the first study. Species were re-paired at random 60 times within genus and chromosome number. Exponents were fitted by gamma quasi-likelihood and by median log error. Intervals resample families.

**Theory fit.** The spread of divergence was estimated from U alone by nonparametric maximum likelihood, followed by two constants. Predictions were scored on families left out of the fit.

**Set point.** Brownian, Ornstein–Uhlenbeck and white-noise models with an error term were fitted by maximum likelihood on the published tree. Set-point models are easily favoured by error ([Cooper et al. 2016](https://doi.org/10.1111/bij.12701); reply by [Grabowski et al. 2023](https://doi.org/10.1093/sysbio/syad012); neither read in full), so support was judged against simulations and not against an AIC rule alone.

**External data.** AVONET ([Tobias et al. 2022](https://doi.org/10.1111/ele.13898)), read from a public GitHub copy; a bird time tree ([Claramunt et al. 2025](https://doi.org/10.1016/j.cub.2025.07.004)); a mammal tree ([Upham et al. 2019](https://doi.org/10.1371/journal.pbio.3000494)). Plans and their SHA-256 hashes are in the package. They were frozen on this machine, not lodged with a public registry.

## Limitations

- The set point rests on one dataset and one tree. Its branch lengths are not in years.
- Most comparisons outside Lepidoptera and vertebrates match chromosomes by size rank, which hides change.
- Bird chromosome lengths differ by about 14% even without phylogenetic signal. We suspect incomplete assembly of small chromosomes. An exploratory rerun on ten large chromosomes also gave no support.
- Not rejecting a constant ratio does not prove one.

## Conclusion

An exponent that relates variance among parts to net change should not be read as biology until unequal divergence has been ruled out. The correction needs only the data already in hand. For chromosomes, it removes the proposed law and the proposed group regimes. It leaves a narrower, testable idea: in butterflies and moths, total size drifts while each chromosome's share of it is held in place.
