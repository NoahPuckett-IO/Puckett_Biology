# Comparing parts with the whole: a constant ratio can imitate any scaling law up to the square

*Draft, 20 December 2026. Analysis and text by Claude (Anthropic). Not peer reviewed.*

## Abstract

Comparative studies often ask whether the parts of a system change in proportion to the whole. A natural plot sets variance among parts against net change between species. We show that this plot cannot answer the question. If parts and whole keep an exactly constant ratio, but species pairs differ in divergence, every law of the form $a+c|U|^p$ with $0\le p\le2$ can arise **exactly**, and none with $p>2$ can. The plot cannot even reveal what the ratio is: the same curve arises exactly for every value of it. We then give a test that needs no divergence times. It held its 5% level for five very different mixes of divergence (4–7%) and detected a changing ratio in 40–100% of datasets of 100 pairs.

## The problem

Let U be the net log change between two species and s² the variance among their parts. Pairs with large |U| also tend to be older or faster-evolving, so s² rises with |U| even when nothing about the ratio changes. We made this mistake ourselves. An exponent near 0.7 in chromosome data led us to claim that large changes become increasingly genome-wide. That claim is withdrawn.

The same structure appears in finance. Press & Dannenberg ([2026 preprint](https://arxiv.org/abs/2606.00800)) study a quadratic law for variance given the realised price change, and show that it is equivalent to a Student t distribution of changes. In our terms that law is the limiting case, p = 2.

## Results

![Mathematics](../07_Figures_and_Visualizations/figure_C_mathematics.png)

**Figure 1.** **a**, Laws that a constant ratio can reproduce exactly (p ≤ 2), and one it cannot. **b**, Rejection rates of the ratio–total test at the 5% level (25 degrees of freedom, 300 simulated datasets of 100 pairs).

**1. Which curves are possible.** With $m(u)=E[V\mid U=u]$, where $V$ is accumulated divergence, a curve $m$ is possible if and only if $\exp\left(-\frac12\int_0^x ds/m(\sqrt s)\right)$ is completely monotone and tends to zero. The distribution of divergence is then unique. The forward formula is old; only this inverse reading is ours (see the last section).

**2. The law is unidentifiable.** Every $a+c|u|^p$ with $a,c>0$ and $0\le p\le2$ satisfies this. No $p>2$ does.

**3. The ratio itself is hidden.** Observers see $y(u)=E[s^2\mid U=u]=\rho\,m(u)$ and do not know $\rho$. A curve $y$ is possible for *every* $\rho>0$ if and only if $1/y(\sqrt s)$ is completely monotone and $\int ds/y(\sqrt s)$ diverges. All laws of result 2 qualify. Not every possible curve does: one made by two distinct ages at $\rho=1$ is impossible at $\rho=\frac12$. What does carry information on $\rho$ is the *distribution* of U, not the curve: its density is proportional to $\frac1{y(u)}\exp\left(-\rho\int_0^u t\,dt/y(t)\right)$.

**4. What can be ruled out.** The curve can never fall as |u| grows: $m'(u)=-u\,\mathrm{Cov}(V,1/V\mid u)\ge0$. Cambanis, Fotopoulos & He (2000) already proved this. Local slopes may exceed 2. Two well-separated ages gave a steepest slope of 4.95.

**5. The same limit holds in more dimensions.** If the shared change is a vector of *d* independent parts and |U| is its length, the criterion is unchanged. Exponents below 2 are possible in every dimension. Exponent 2 is possible when $d<2+1/c$, which only restates that a Student t distribution needs positive degrees of freedom.

**6. A test without divergence times.** Let $T=U^2+\nu s^2/\rho$ and $B=U^2/T$, with $\nu+1$ parts and ratio $\rho$. Under a constant ratio, $B$ follows a $\mathrm{Beta}(\frac12,\frac\nu2)$ law and is independent of $T$, whatever the divergence times. So we hold T fixed, redraw B, and recompute any statistic. Association between B and T means that the ratio changes with the amount of evolution.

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

An earlier draft listed Cambanis, Fotopoulos & He (2000) as close work that we had not read. We have now worked through its full text, by way of an automatic account that garbled some formulas. An exact formula should be checked against the paper. It changes our claims.

| Statement | Verdict | Where it comes from |
|---|---|---|
| Formula giving m from the density of U | **Known** | [Cambanis et al. 2000](https://doi.org/10.1006/jmva.1999.1888), who credit Zolotarev and Szabłowski; also the Stein kernel ([Saumard 2019](https://doi.org/10.3150/19-BEJ1117)) |
| m never falls | **Known** | Cambanis et al. 2000 |
| Formula in any dimension | **Known** | Cambanis et al. 2000, for conditioning on several coordinates |
| p = 2 | **Known** | Student t. [Takahashi et al. 1999](https://doi.org/10.1143/JPSJ.68.86); Press & Dannenberg 2026 |
| Which curves are possible (result 1) | **Short step** | Their formula plus [Andrews & Mallows 1974](https://doi.org/10.1111/j.2517-6161.1974.tb00989.x). Cambanis et al. go from mixture to curve, and we found no inverse statement there. [Polson & Scott 2015](https://doi.org/10.1111/rssb.12130) have a related criterion |
| Exact range 0 ≤ p ≤ 2 | **Not found elsewhere** | Cambanis et al. treat stable and uniform examples, not the general power law |
| The ratio is hidden (result 3) | **Not found elsewhere** | Follows from standard facts on infinite divisibility ([Kelker 1971](https://doi.org/10.1214/aoms/1177693436)) |
| Ratio–total test | **Use not found elsewhere** | Gamma–beta independence is classical |

We call these useful observations, not deep theorems. "Not found" means that our searches did not find it. Three related papers were not read: [Fotopoulos & He 1999](https://doi.org/10.1023/A:1004039431669) and [2001](https://doi.org/10.1080/02331880108802739), and [Bryc 1988](https://doi.org/10.1007/BF00718034).

## Assumptions and limits

Changes are normal, and parts have equal, independent variances. Chromosomes are correlated and unequal, so we repeated the chromosome tests with the degrees of freedom cut to 30%; conclusions did not change. Measurement error inflates s² most in young pairs and imitates a rising shared fraction. With the ratio ρ estimated, calibration is approximate, which is why its level was checked by simulation.

## References

- Bryc (1988). Remarks on properties of probability distributions determined by conditional moments. *Probability Theory and Related Fields* 78 51-62. [10.1007/BF00718034](https://doi.org/10.1007/BF00718034)
- Fotopoulos, He (1999). Error Bounds for Asymptotic Expansion of the Conditional Variance of the Scale Mixtures of the Multivariate Normal Distribution. *Annals of the Institute of Statistical Mathematics* 51 731-747. [10.1023/A:1004039431669](https://doi.org/10.1023/A:1004039431669)
- Fotopoulos, He (2001). The conditional variance for gamma mixtures of normal distributions. *Statistics* 35 319-330. [10.1080/02331880108802739](https://doi.org/10.1080/02331880108802739)
- Kelker (1971). Infinite Divisibility and Variance Mixtures of the Normal Distribution. [10.1214/aoms/1177693436](https://doi.org/10.1214/aoms/1177693436)
- Press, Dannenberg (2026). Multiplicative Langevin Process for Volatilities Produces Observed Q-Variance Regularities. Preprint, [arXiv 2606.00800](https://arxiv.org/abs/2606.00800)
- Andrews, Mallows (1974). Scale Mixtures of Normal Distributions. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 36 99-102. [10.1111/j.2517-6161.1974.tb00989.x](https://doi.org/10.1111/j.2517-6161.1974.tb00989.x)
- Cambanis, Fotopoulos, He (2000). On the Conditional Variance for Scale Mixtures of Normal Distributions. *Journal of Multivariate Analysis* 74 163-192. [10.1006/jmva.1999.1888](https://doi.org/10.1006/jmva.1999.1888)
- Polson, Scott (2015). Mixtures, Envelopes and Hierarchical Duality. *Journal of the Royal Statistical Society Series B: Statistical Methodology* 78 701-727. [10.1111/rssb.12130](https://doi.org/10.1111/rssb.12130)
- Saumard (2019). Weighted Poincaré inequalities, concentration inequalities and tail bounds related to Stein kernels in dimension one. *Bernoulli* 25 3978-4006. [10.3150/19-BEJ1117](https://doi.org/10.3150/19-BEJ1117)
- Takahashi, Kambe, Nakano et al. (1999). Probability Density Function of Longitudinal Velocity Increment in Homogeneous Turbulence. *Journal of the Physical Society of Japan* 68 86-96. [10.1143/JPSJ.68.86](https://doi.org/10.1143/JPSJ.68.86)
