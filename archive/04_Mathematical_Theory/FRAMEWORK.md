# One framework, and what would break it

*Draft, 20 December 2026. This describes the data. It does not explain the cause.*

## The model
For region $r$ in species $s$, log region length is

$$y(r,s)=a(r)+g(s)+\pi(s)\,e(r)+\lambda(s)\,\ell(r)+\gamma(c,s)\,e(r)+\varepsilon(r,s).$$

- $a(r)$ is the usual size of the region. $g(s)$ is the size of the genome.
- $e(r)$ is closeness to the chromosome end and $\ell(r)$ is log region length.
- $\pi(s)$ is the **placement index** of the species: one number per species, the shared part of the chromosomes' shifts (each chromosome also has its own part, $\gamma$).
- $\gamma(c,s)$ is the same thing for a single chromosome $c$. $\varepsilon$ is local and shared only by neighbours.

$\pi(s)$ changes along the tree roughly like a random walk, with rates that differ between branches. The shared fraction is

$$\phi=\frac{\mathrm{Var}(\Delta\pi)}{\mathrm{Var}(\Delta\pi)+\mathrm{Var}(\Delta\gamma)}\approx \tfrac13\text{ to }\tfrac12.$$

$\phi$ depends on whether local clusters of change are counted in $\gamma$ or in $\varepsilon$; one variance model gave 0.39 (`RESPONSE_TO_EXTERNAL_AUDIT.md`).

In words: **most change is local and random. On top of it, each genome carries an inherited tendency to hold DNA nearer the ends or nearer the middles of its chromosomes.**

## What follows, and what happened

| Prediction | Result | Verdict |
|---|---|---|
| Half of a genome predicts the other half. With 20 chromosomes and $\phi=0.39$, ten against ten should give about $10\phi/(1+9\phi)=0.86$ before noise | 0.74 to 0.91 over species | **Held** |
| Relatives predict a species | 51–85% of variance, one species left out | **Held** |
| Prediction survives with other species, genes and chromosomes | 0.74, 0.67, 0.60 (frozen) | **Held** |
| Two assemblies of one species show no shared shift | −0.012 to 0.020 in 12 pairs | **Held** |
| Placement is inherited beyond genome size | Six of seven sets | **Held, not in bird set 2** |
| Both ends take part | Sparse maps: undecided, lean to one end. Dense maps and moths: both | **Mixed; frozen test failed** |
| Introns move with the gaps between genes | Vertebrates yes; insects, plants, sharks not seen | **Held in vertebrates** |
| A moved region follows its new place | Moths yes; fishes and birds not seen | **Mixed** |
| Large shifts are a separate class of events | A continuum predicts better | **Rejected**, our own earlier claim |
| The trait exists in fungi too | Frozen test: −0.08, P = 0.97; low power | **Failed.** The framework is limited to animals and plants |

## Why some comparisons show it and others do not
1. **Too few regions.** The correlation between two chromosomes is diluted by noise in each. In birds and mammals regions change little, so noise dominates.
2. **Too little difference in the index.** Two close relatives with the same index show nothing, however much their genomes have changed elsewhere. Sizes of shift are very uneven, so many pairs are near zero.
3. **A large chromosome-specific part.** In sharks, only about a fifth of the shift is shared.
4. **Size.** In birds, pairs that differ in region length also differ in placement.

These are properties of measurement and of the trait. They need no on–off process.

## Chromosome proportions
Local changes average out, so a chromosome's share of the genome drifts slowly. The term $\pi\,e(r)$ barely matters for proportions if position counts as a share of the chromosome. If it counts in base pairs, small chromosomes should change more. We could not tell the two apart (5.2% and 5.0% of variance, P = 0.66). So conserved proportions do not *need* regulation. That does not show that regulation is absent.

## Existing theories

| Theory | Fits | Does not fit |
|---|---|---|
| One growth dial on a fixed landscape | Bird set 2 (everything), bird set 1 (much), fish set 1 (in part) | Moths, fish set 2, mammals: inheritance without size |
| Recombination drives DNA loss, and its placement evolves | Inherited, genome-wide, graded | Base composition does not shift together with length (P = 0.40) |
| Bursts of mobile elements with preferred sites | Uneven rates; introns and gaps together | Frozen repeat test failed, with limited power |
| Centromeres and their surroundings grow or shrink | Plants; sparse vertebrate maps | Moths have no single centromere; dense maps show both ends |
| Exchange between chromosome tips | Agreement between chromosomes | Gradients reach far into the chromosome |
| An inherited difference in *deletion* between ends and middles | Everything above | **Supported in birds** (frozen alignment test W2) |
| Two dials (global gain and loss rates) on one shared landscape | Inheritance, link to size | **Rejected** (frozen D1–D3) |

**No existing theory explains all of it.** The deletion line is now partly supported, in birds only.

## New predictions that could fail
1. In a vertebrate order not used here, half of the chromosomes predict the other half with r above 0.5 over at least 30 species.
2. In alignments, index differences reflect a different balance of gain and loss at ends and middles, the same on gene-rich and gene-poor chromosomes of similar length.
3. In plants, the shift concentrates near mapped centromeres.
4. A new assembly moves a species' index by less than a fifth of the spread in its group.
5. Further bird sets keep the link between region length and placement.

## What would break the framework
1. Shared shifts vanish when regions are aligned base by base.
2. Independent long-read assemblies of one species differ by a shared shift.
3. Prediction across data sets fails in new groups.
4. Inheritance beyond size fails in most new sets, as it did in bird set 2.

Pairs with the largest shifts: `06_Reproducible_Code/tables/episodic_pairs_named.csv` (the file keeps its old name).

## Seventh round: a mechanism, tested
**Two dials (rejected).** If lineages differed only in global rates of gain $G_s$ and loss $L_s$ on a shared landscape, the placement shift would be $a\,\Delta G-b\,\Delta L$. Size and placement would then share a fraction
$$R^2=1-\frac{(a-b)^2\sigma_G^2\sigma_L^2(1-\rho^2)}{\mathrm{Var}(\Delta S)\,\mathrm{Var}(\Delta P)}$$
of their variance, which reaches 1 when the two profiles are the same, and is small when gain and loss are coupled ($\rho\to1$, as in the accordion model of Kapusta et al. 2017). Formula checked by simulation (`139`). The frozen test in birds failed: dials read at chromosome centres do not predict shifts elsewhere.

**Moving landscape (supported for loss).** The placement of loss differs between sisters, with a weak tendency shared across chromosomes (52% of chromosome pairs agree in direction). A model that fits: each lineage carries its own loss profile $L_s\,\lambda_s(x)$, and $\lambda_s$ evolves on the tree. A candidate is the recombination landscape, known to drive DNA loss (Nam & Ellegren 2012) and to differ between species as a whole-genome property (Brazier & Glémin 2022).

**Predictions that could fail**
6. Sister birds whose male recombination maps differ in how far crossovers crowd toward the ends will differ in loss placement in the same direction.
7. Long-read assemblies of the 26 bird pairs will keep the loss result and lose most of the gain result.
8. In mammals aligned to human, loss placement will agree across chromosomes, with clean same-species controls.

## Eighth round
- The one-factor reading of the statistics, unanimity and a lower bound for the share: `FACTOR_MODEL.md`.
- Rival mechanisms and their tests: `MECHANISMS.md`. Two dials rejected; recombination and effective-population-size predictions not supported; assembly at GC-rich ends not excluded for birds.
- Prediction 7 above stands. Prediction 8 (mammals) is now frozen as `FROZEN_PLAN_MAMMAL_ALIGNMENTS.md`.
