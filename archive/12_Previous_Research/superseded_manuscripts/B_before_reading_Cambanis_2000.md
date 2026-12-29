# Comparing parts with the whole: a constant ratio can imitate any scaling law up to the square

*Draft, 20 December 2026. Analysis and text by Claude (Anthropic). Not peer reviewed.*

## Abstract

Comparative studies often ask whether the parts of a system change in proportion to the whole. A natural plot sets variance among parts against net change between species. We show that this plot cannot answer the question. If parts and whole keep an exactly constant ratio, but species pairs differ in divergence, every law of the form $a+c|U|^p$ with $0\le p\le2$ can arise **exactly**, and none with $p>2$ can. We characterise all curves a constant ratio can produce. We then give a test that needs no divergence times. It held its 5% level for five very different mixes of divergence (4–7%) and detected a changing ratio in 40–100% of datasets of 100 pairs.

## The problem

Let U be the net log change between two species and s² the variance among their parts. Pairs with large |U| also tend to be older or faster-evolving, so s² rises with |U| even when nothing about the ratio changes. We made this mistake ourselves. An exponent near 0.7 in chromosome data led us to claim that large changes become increasingly genome-wide. That claim is withdrawn.

## Results

![Mathematics](../07_Figures_and_Visualizations/figure_C_mathematics.png)

**Figure 1.** **a**, Laws that a constant ratio can reproduce exactly (p ≤ 2), and one it cannot. **b**, Rejection rates of the ratio–total test at the 5% level (25 degrees of freedom, 300 simulated datasets of 100 pairs).

**1. Which curves are possible.** With $m(u)=E[V\mid U=u]$, where $V$ is accumulated divergence, a curve $m$ is possible if and only if $\exp\left(-\frac12\int_0^x ds/m(\sqrt s)\right)$ is completely monotone and tends to zero. The distribution of divergence is then unique.

**2. The law is unidentifiable.** Every $a+c|u|^p$ with $a,c>0$ and $0\le p\le2$ satisfies this. No $p>2$ does.

**3. What can be ruled out.** The curve can never fall as |u| grows: $m'(u)=-u\,\mathrm{Cov}(V,1/V\mid u)\ge0$. Local slopes may exceed 2. Two well-separated ages gave a steepest slope of 4.95.

**4. The same limit holds in more dimensions.** If the shared change is a vector of *d* independent parts and |U| is its length, the criterion is unchanged. Exponents below 2 are possible in every dimension. Exponent 2 is possible when $d<2+1/c$.

**5. A test without divergence times.** Let $T=U^2+\nu s^2/\rho$ and $B=U^2/T$, with $\nu+1$ parts and ratio $\rho$. Under a constant ratio, $B$ follows a $\mathrm{Beta}(\frac12,\frac\nu2)$ law and is independent of $T$, whatever the divergence times. So we hold T fixed, redraw B, and recompute any statistic. Association between B and T means that the ratio changes with the amount of evolution.

Proofs: `04_Mathematical_Theory/THEOREMS.md`. A second, independent check built the mixing law by Laplace inversion and recovered the curve from simulated draws (`THEOREM_VERIFICATION.md`). The first numerical checks agree: for p between 0.5 and 2 the fitted mixture matched the target curve within 6%, and for p = 2.5 and 3 it missed by 85% or more.

## Application

| Data | Pairs | Association of B with T | P |
|---|---|---|---|
| Lepidoptera, matched chromosomes | 89 | −0.10 | 0.33 |
| Birds, matched chromosomes | 30 | 0.02 | 0.93 |
| Fishes, matched chromosomes | 57 | −0.11 | 0.44 |
| Mammals, matched chromosomes | 46 | −0.03 | 0.87 |
| Bird body measurements | 9,535 | 0.06 | 0.0005 |

No matched-chromosome dataset rejects a constant ratio. This corrects the original question at its root, with one caution. In Lepidoptera, dated branches *do* show a rising shared fraction, and this test missed it. With 89 pairs, the test is less informative than real divergence times, which should be used when available.

The bird-body data show a small but clear departure. Earlier dated analysis had suggested a difference in the same direction (0.07, −0.01 to 0.16).

Among pairs matched only by chromosome size rank, plants (0.21, P = 0.0005), other animals (0.23, P = 0.01) and vertebrates (−0.15, P = 0.01) also depart. Rank matching distorts variance, and six groups were tested, so we do not interpret these.

## What is new and what is not

- **Known:** the formula linking m to the density of U. It is the Stein kernel ([Saumard 2019](https://doi.org/10.3150/19-BEJ1117)) and appears in turbulence research ([Takahashi et al. 1999](https://doi.org/10.1143/JPSJ.68.86), who fitted the case p = 2). Also known: the criterion for normal variance mixtures ([Andrews & Mallows 1974](https://doi.org/10.1111/j.2517-6161.1974.tb00989.x)), and the independence of a ratio and a total for gamma variables. None of these papers was read in full.
- **Close earlier work not yet read in full:** [Cambanis, Fotopoulos & He 2000](https://doi.org/10.1006/jmva.1999.1888) study this very conditional variance and derive properties of it. Monotonicity is probably there. We saw only the abstract; the open copy would not load.
- **A short step from known results:** the criterion for m. It joins the Stein-kernel formula to Andrews & Mallows. A related sufficient condition is in [Polson & Scott 2015](https://doi.org/10.1111/rssb.12130).
- **Not found elsewhere, in a limited search:** the exact range 0 ≤ p ≤ 2 with its meaning for comparative data, the statement for any dimension, and the conditional test as a tool for comparing parts with the whole. We call these useful observations, not deep theorems.

## Assumptions and limits

Changes are normal, and parts have equal, independent variances. Chromosomes are correlated and unequal, so we repeated the chromosome tests with the degrees of freedom cut to 30%; conclusions did not change. Measurement error inflates s² most in young pairs and imitates a rising shared fraction. With the ratio ρ estimated, calibration is approximate, which is why its level was checked by simulation.

## References

- Andrews, Mallows (1974). Scale Mixtures of Normal Distributions. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 36 99-102. [10.1111/j.2517-6161.1974.tb00989.x](https://doi.org/10.1111/j.2517-6161.1974.tb00989.x)
- Cambanis, Fotopoulos, He (2000). On the Conditional Variance for Scale Mixtures of Normal Distributions. *Journal of Multivariate Analysis* 74 163-192. [10.1006/jmva.1999.1888](https://doi.org/10.1006/jmva.1999.1888)
- Polson, Scott (2015). Mixtures, Envelopes and Hierarchical Duality. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 78 701-727. [10.1111/rssb.12130](https://doi.org/10.1111/rssb.12130)
- Saumard (2019). Weighted Poincaré inequalities, concentration inequalities and tail bounds related to Stein kernels in dimension one. *Bernoulli* 25 3978-4006. [10.3150/19-BEJ1117](https://doi.org/10.3150/19-BEJ1117)
- Takahashi, Kambe, Nakano et al. (1999). Probability Density Function of Longitudinal Velocity Increment in Homogeneous Turbulence. *Journal of the Physical Society of Japan* 68 86-96. [10.1143/JPSJ.68.86](https://doi.org/10.1143/JPSJ.68.86)
