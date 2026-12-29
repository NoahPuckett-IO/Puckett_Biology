# A one-factor model of chromosome shifts, and what it implies for the statistics we report

*20 December 2026. Numbers from `06_Reproducible_Code/tables/factor_theory.csv` (script 143) unless stated. Nothing here is a new theorem; the value is in linking three statistics that we and two auditors reported, and in what they imply.*

## Model
Within a species pair $p$, standardise the shift of chromosome $c$ as $z_{pc}=\sqrt{\rho_p}\,F_p+\sqrt{1-\rho_p}\,e_{pc}$, with $F_p,e_{pc}$ independent standard normals. $\rho_p$ is the correlation between the shifts of two chromosomes of that pair, and varies between pairs.

## Three statistics, one parameter
1. **Coordination.** The statistic of the frozen tests, $\sum_p\big[(\sum_c z_{pc})^2-\sum_c z_{pc}^2\big]/(n_p-1)\,/\sum_p n_p$, estimates the pair-weighted mean of $\rho_p$. Birds, loss: 0.049.
2. **Direction agreement.** Two chromosomes share a sign with probability $\tfrac12+\arcsin(\rho_p)/\pi$ (Sheppard 1899), so mean agreement is $\tfrac12+E[\arcsin\rho_p]/\pi$. From 0.049 this predicts **51.6%**; the second auditor and we observed **51.96%**.
3. **Unanimity.** $P(\text{all } n \text{ same sign})=2\int\Phi\!\big(\sqrt{\rho/(1-\rho)}\,f\big)^n\phi(f)\,df$. For $n=16$: 0.0004 at $\rho=0.049$, 0.011 at 0.2, 0.067 at 0.4. **Among 26 bird pairs, 0.01 unanimous pairs are expected.** None was seen. The largest majority was 13 of 16. The distribution of majority counts fits the model (P = 0.69).

**Consequence.** Unanimity is the wrong yardstick. A genome-wide component that explains a few percent of each chromosome's observed shift is real and detectable over many pairs, yet almost never makes all chromosomes of one pair agree. Words like "on all chromosomes" or "the same way on every chromosome" were wrong and have been removed.

## Fragility is expected when pair effects are heavy-tailed
If $\rho_p$ varies strongly between pairs, a few pairs carry most of the coordination. Dropping the three most influential bird pairs left 0.013 (P = 0.23 in the usual test). Under the model with heavy-tailed $\rho_p$ (Student t with 3 degrees of freedom, squared), the same trimming leaves a median of −0.004, and 80% of simulations end below the observed 0.013. Against a null that applies the same trimming to sign-flipped data, 0.013 is still high (P = 0.008). The fragility is what a continuum of pair effects predicts. It does not show that the result is spurious. It does mean that the result says little about a *typical* pair.

## How much is shared: a lower bound, not a limit
For two disjoint halves of a chromosome, separated by $g$ regions, the product of their slopes estimates $\sigma^2_{\text{shared}}+\sigma^2_{\text{chrom}}+C(g)$, where $C(g)$ is the covariance from local clusters of change at lag $g$. The share $\sigma^2_{\text{shared}}/(\cdot)$ rises as $C(g)$ falls. In the dense maps the shared variance is constant (0.198 to 0.208) while the total falls from 0.60 to 0.38 at $g=15$, without levelling off. An exponential fit was degenerate. **So the share with local clusters fully removed cannot be estimated from these data; at least 0.53.**

## Terminal zone or gradient (exploratory)
A shift profile can be a gradient, $s(x)=\alpha x$, or confined to the chromosome ends, $s(x)=\beta\,\mathbf 1\{x>1-\varepsilon\}$. Removing the outer $\varepsilon$ fraction of each chromosome keeps the first (with less leverage) and removes the second.

| Data | Outer 10% removed | Reading |
|---|---|---|
| Moths, fishes (2 sets), squamates, plants, other insects, sharks | Agreement remains (P ≤ 0.0005) | Gradient |
| Dense Ensembl maps, 41 pairs, mostly mammals | Remains (0.110, P = 0.0001); same-species pairs: nothing anywhere | Gradient |
| Birds (2 sets), mammals (2 sparse sets), reptiles set 3, amphibians set 1 | Gone or weak | Terminal, **or too few interior regions** |
| Bird alignments, 5 windows per chromosome | Gone without the end windows; carried by the end at the high coordinate | Terminal, **or too coarse** |

Sparse sets with few regions lose most of their leverage when the ends are cut. The dense mammal maps show a gradient. So we do **not** claim two classes of genomes. Whether birds are an exception needs dense or long-read data.

## What would be new
Sheppard's formula and the unanimity integral are classical. The split estimator and its bias are elementary. The terminal-versus-gradient contrast is a measurement design, not a theorem. We claim no new mathematics in this note.
