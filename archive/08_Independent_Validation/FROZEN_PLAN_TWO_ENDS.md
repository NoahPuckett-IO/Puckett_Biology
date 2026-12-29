# Frozen plan: both ends, or the centromere?

Written 20 December 2026, before any chromosome was split into its two halves. The folded shift (ends against middle) is known in these data; nothing about single halves is.

**Rival explanation.** The shift may have nothing to do with chromosome ends. In many species the centromere lies near one end; in others it lies near the middle. If pericentromeric DNA grows or shrinks, or centromeres move, folded position would show an "end shift" on all chromosomes.

**Measure.** Each chromosome is cut at its midpoint. Regions whose half differs between the two species are dropped. In each half separately, the log length ratio is regressed on closeness to that half's own end, with region length as covariate. The halves share no region. At least 6 regions per half.

- *Within*: mean product of the two halves of the same chromosome.
- *Across*: mean product of halves of different chromosomes.
- Ratio Q = within / across, pooled over species pairs (each pair scaled to the same total variance; precision weights as in `85_precision.py`).

| Model | Expected Q |
|---|---|
| Both ends change together | 1 |
| Only one end per chromosome changes (acrocentric centromere or a single telomere effect) | 0 |
| Chromosome-specific changes on top of a shared shift | above 1 |

**Predictions.**

| | Prediction | Passes if |
|---|---|---|
| T1 | Halves of different chromosomes agree | P < 0.05, sign flips of whole chromosomes |
| T2 | The two halves of one chromosome agree | P < 0.05, sign flips of single halves, one-sided |
| T3 | Both-ends model | 95% bootstrap interval of Q over species pairs excludes 0 **and** includes 1 |

**What would count against us.** Q near 0. Then the claim about chromosome ends is wrong, and the pattern is centromeric. Groups with holocentric chromosomes (moths) cannot show the centromere effect, so the decisive result is Q in vertebrates and plants, pooled without Lepidoptera.

Holm correction over T1 and T2 in the pooled non-lepidopteran data. Groups are reported separately without verdicts.
