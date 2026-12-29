# A constant ratio can imitate any scaling law up to the square

*Noah Puckett · December 2026 · mathematics and text by Claude, an AI system · not peer reviewed*

**In one sentence.** If the parts of a system always change in strict proportion to the whole, a plot of variance among parts against net change can still show any law $a+c|U|^p$ with $0\le p\le 2$, so the exponent says nothing about whether the ratio is constant.

**Status.** Proved, with numerical checks by two programs. A probabilist has not checked the proofs.

## The question

Let $U$ be the net log change between two species and $s^2$ the variance among their parts, for example their chromosomes. Pairs that split longer ago tend to have larger values of both. Suppose the ratio of the two variances is exactly constant and only the divergence differs between pairs. Which curves $E[s^2\mid U=u]$ can appear?

## The idea

A mixture over divergence times is a mixture of normal distributions. Bernstein's theorem says which functions are such mixtures, and that turns the question into a condition that can be checked for any proposed curve.

## The results

1. **Which curves are possible.** A curve $m$ is possible if and only if $\exp\left(-\frac12\int_0^x ds/m(\sqrt s)\right)$ is completely monotone and tends to zero.
2. **The exponent range.** Every $a+c|u|^p$ with $a,c>0$ and $0\le p\le2$ is possible. No $p>2$ is.
3. **The curve hides the ratio.** Each of those laws can arise for every value of the constant ratio.
4. **A test that works anyway.** Fixing the total $T=U^2+\nu s^2/\rho$ and redrawing the split between its parts tests a constant ratio without divergence times. Its level stayed at 4 to 7% in simulation.

![Curves a constant ratio can make](../../archive/07_Figures_and_Visualizations/figure_C_mathematics.png)

## Where it came from

An early version of this project fitted an exponent near 0.7 to chromosome data and read it as biology. These results show that the reading was not justified, and the claim is withdrawn.

## What was known before

The density formula, the fact that the curve never falls, and the formula in several dimensions are due to [Cambanis, Fotopoulos and He (2000)](https://doi.org/10.1006/jmva.1999.1888) and authors they credit. The inverse reading and the exact range of exponents were not found there. Three related papers have not been read.

## Files

- Paper: [PDF](../../papers/constant-ratio/constant_ratio.pdf). Proofs: [THEOREMS](../../archive/04_Mathematical_Theory/THEOREMS.md). Checks: [verification](../../archive/04_Mathematical_Theory/THEOREM_VERIFICATION.md).
- Scripts: [first check](../../archive/06_Reproducible_Code/14_theorem_checks.py), [second check](../../archive/06_Reproducible_Code/63_theorem_independent.py).

## Checking it

`python verify.py` checks numerically that the condition holds for p up to 2 and fails above it, and checks the case p = 2 by direct integration. It is a check of the theorem and does not replace the proof.
