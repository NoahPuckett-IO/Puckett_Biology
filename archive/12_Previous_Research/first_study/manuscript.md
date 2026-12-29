# Genome size change is mostly shared by all chromosomes where genomes change most

*Preprint-style manuscript. Analysis and text by Claude (Anthropic), 18 December 2026. Not peer reviewed.*

## Abstract

When a genome grows, which chromosomes gain the DNA? Cytogenetic studies have reported equal, proportional and size-biased gains, mostly one genus at a time. We compiled autosome lengths for 8,699 eukaryotic species with chromosome-level genomes, split them by family into exploration and confirmation halves, and wrote the main hypotheses down before analysing either.

In 89 independent pairs of butterflies and moths with known chromosome homology, 95% of the variance in chromosome-length change was shared by all chromosomes (95% interval 92–96%). Genome-wide variance was about 480 times that expected if chromosomes changed independently. Chromosomes rich in repeats did not grow faster: the slope of growth on relative repeat density was 0.09 (−0.24 to 0.44), where strictly local copying predicts 1.

Across eukaryotes, concerted change was common but not universal. The shared fraction was 0.62 (0.53–0.71) in the confirmation half, highest in Lepidoptera, plants and non-insect invertebrates, and 0.19 in vertebrates. Equal increments were rejected for the pooled data, but not in every group. Chromosome-specific variance rose with genome-wide change with an exponent of 0.69 (0.47–1.09), well below the 2 expected if local change were a fixed fraction of growth. Large genome-size differences therefore become increasingly genome-wide. Several of our predictions failed, and we report them.

## What is new, and what is not

**Already known**

- [Li et al. 2011](https://doi.org/10.1093/molbev/msr011) found that the spread of chromosome sizes scales with mean size across 68 species, which implies roughly proportional growth.
- [Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4) noted that the proportional length of ancestral linkage groups is broadly conserved across Lepidoptera, without a statistic.
- [Choulet et al. 2010](https://doi.org/10.1105/tpc.110.074187) (not read in full) found wheat expansion even at large scale but uneven between neighbouring genes.

**Contributed here**

1. A split of chromosome-length change into a shared and a chromosome-specific part, estimated in about 1,660 congeneric pairs, 89 pairs with published homology and 148 vertebrate pairs with gene-based homology.
2. An allocation law, e = 1 + κ(q − 1), that contains the three historical patterns as special cases, and a first test of it.
3. The finding that chromosome-specific variance grows much more slowly than the square of genome-wide change.
4. A measurement of how evenly genomes expand from 30 kb to whole chromosomes.

We found no earlier study that does these. That reflects our searches, not proof of absence.

## Background

Three answers compete. [Raina & Rees 1983](https://doi.org/10.1038/hdy.1983.38) concluded that *Vicia* chromosomes gain equal amounts whatever their size. Proportional gains were reported in *Allium* ([Peruzzi et al. 2016](https://doi.org/10.1080/11263504.2016.1149123), not read in full) and constant karyotype shape in *Hippeastrum* ([Poggio et al. 2014](https://doi.org/10.1093/aobpla/plu029), not read in full). In many Liliaceae, DNA went mainly to the shorter chromosomes ([Peruzzi et al. 2008](https://doi.org/10.1093/aob/mcn230), read in part). Assemblies of grasses show fairly uniform expansion ([Liu et al. 2023](https://doi.org/10.1186/s12870-023-04644-7), not read in full).

Mechanisms pull in different directions. Recombination, which is denser on small chromosomes, may purge DNA ([Nam & Ellegren 2012](https://doi.org/10.1371/journal.pgen.1002680), not read in full), yet small lepidopteran chromosomes are the repeat-rich ones ([An & Nam 2025](https://doi.org/10.1093/gbe/evaf137), not read in full). Single chromosomes can also expand alone, as the *Drosophila* dot chromosome does ([Stanek et al. 2025](https://doi.org/10.1093/molbev/msaf304), not read in full). Genome size as a whole evolves proportionally ([Oliver et al. 2007](https://doi.org/10.1101/gr.6096207), not read in full), and coordinated change of all repeats was proposed long ago ([Gregory & Hebert 1999](https://doi.org/10.1101/gr.9.4.317), not read in full). Other models address chromosome-size distributions under fission and fusion ([Setter 2023](https://doi.org/10.1101/2023.08.15.553394), preprint, not read in full).

## Theory

Let chromosome *i* have length Lᵢ, of which Rᵢ is repeats. Each repeat base is copied at rate *u* and lost at rate *v*. A copy stays on its own chromosome with probability λ; otherwise it lands anywhere in proportion to target length. Let qᵢ be the repeat density of chromosome *i* relative to the genome. Summing gains and losses and dividing by genome-wide growth gives the instantaneous growth elasticity:

**eᵢ = 1 + κ(qᵢ − 1),  κ = (uλ − v)/(u − v)**

- **κ = 0**: every chromosome grows in proportion to its length.
- **κ = 1**: growth follows existing repeats. If every chromosome also carries the same amount of repeat DNA, gains are equal increments.
- **Other values**: large or small chromosomes are favoured, depending on where repeats sit.

In stochastic simulations with six parameter settings, recovered κ matched the prediction (for example −0.424 ± 0.010 against −0.429).

## Results

### Lepidopteran chromosomes change almost in lockstep

![Lepidoptera chromosomes](fig1_lockstep.png)

**Figure 1. Concerted chromosome growth in Lepidoptera.** **a**, Log change in length of homologous autosomes in 89 phylogenetically independent species pairs (20–29 autosomes each). **b**, Growth elasticity of each of 29 autosomes against its repeat density relative to the genome, averaged over species. Bars: 95% bootstrap intervals over pairs. Data: Wright et al. 2024.

The shared fraction of variance was C = 0.946 (0.921–0.962). The mean squared genome-wide change was 0.115, against 0.00024 expected from independent chromosomes, a ratio Ψ of 479 (321–688).

Elasticities ranged only from 0.84 to 1.11, although repeat density varied about 1.7-fold among chromosomes. The estimate of κ was 0.09 (−0.24 to 0.44). This excludes purely local copying without loss (κ = 1). It does not fix λ, because κ also depends on loss: κ near 0 means λ ≈ v/u.

### Concertedness is common across eukaryotes, but not universal

![Global estimates](fig2_global.png)

**Figure 2. Shared fraction and spread exponent by group.** Congeneric pairs with equal autosome number, matched by size rank. C carries a correction that errs towards understating it. Bars: 95% bootstrap intervals over genera. Pairs per group in the confirmation half: Lepidoptera 232, plants 257, other animals 64, other insects 88, fungi 46, vertebrates 160.

| Confirmation half | Shared fraction C | Excess Ψ | Spread exponent θ |
|---|---|---|---|
| Lepidoptera | 0.77 (0.66–0.85) | 84 | −0.24 (−0.37 to −0.08) |
| Plants | 0.78 (0.66–0.86) | 36 | −0.25 (−0.51 to 0.06) |
| Other animals | 0.77 (0.51–0.89) | 57 | −0.02 (−0.20 to 0.31) |
| Other insects | 0.52 (0.30–0.79) | 8 | −0.38 (−1.02 to 0.07) |
| Fungi | 0.43 (0.20–0.76) | 7 | −0.69 (−1.34 to −0.14) |
| Vertebrates | 0.19 (0.12–0.25) | 9 | −0.72 (−0.92 to −0.46) |
| All | 0.62 (0.53–0.71) | 21 | −0.29 (−0.44 to −0.15) |

θ is 0 for proportional growth and −1 for equal increments. Pooled growth was nearer proportional, with mild evening-out of chromosome sizes in larger genomes. Noisier small chromosomes cannot explain this on their own: simulations give θ ≈ −0.02. Vertebrates and fungi lie closer to equal increments, so the old disagreement partly reflects real differences between groups.

### Vertebrates show where the pattern stops

We matched chromosomes in 148 vertebrate pairs by shared genes, avoiding rank matching. The pooled shared fraction was 0.70 (0.46–0.82), but groups differed: amphibians 0.97, fishes 0.63, mammals 0.30 and birds 0.24. The chromosome-specific SD was similar in all of them (0.09–0.17), while the genome-wide SD ran from 0.07 in mammals to 0.67 in amphibians. Little is shared where genome size barely moves.

### Local change lags behind genome-wide change

![Growth law and scale](fig3_growth_law.png)

**Figure 3. Local change against genome-wide change, and against scale.** **a**, Median chromosome-specific SD in bins of genome-wide change. Dotted: slope if local change were a fixed fraction of growth. **b**, Variance of the log ratio of distances between shared genes, in collinear windows; medians over 89 lepidopteran and up to 148 vertebrate pairs. Open square: median squared genome-wide change in Lepidoptera. Bars: 95% bootstrap intervals.

We fitted s² = a + b|U|ᵖ, where s² is chromosome-specific variance and U is genome-wide change. A fixed local share of growth gives p = 2. Independent local increments accumulating with net growth give p = 1. The exponent was 0.44 (0.37–0.88) in the exploration half, **0.69 (0.47–1.09) in the confirmation half**, and 0.88 (0.60–1.30) in vertebrates with true homology. Lepidoptera alone were uninformative (1.62; 0.61 to the fitting limit). Rank matching lowers p by about 0.2–0.3, which does not bridge the gap to 2.

Within lepidopteran chromosomes, variance of local expansion fell with window size with an exponent of −0.44 (−0.51 to −0.33) below 0.5 Mb and −0.85 (−1.04 to −0.71) from 1 to 8 Mb. Independent events give −1, so neighbouring regions expand together over roughly a megabase. In vertebrates the exponent was −0.75 (−0.92 to −0.57) from 2 to 16 Mb.

### Predictions that failed

- **Universal concertedness (C > 0.5 and Ψ > 10 in every group).** Refuted in vertebrates. Fungi and other insects also missed at least one threshold.
- **Growth follows repeat content.** Refuted in Lepidoptera.
- **Families differ in shared variance much more than in specific variance.** Not supported (SD of logs 1.41 and 1.32); dropped before confirmation.
- **Sex chromosomes are less concerted.** True for the lepidopteran Z (median deviation 1.6 SD against 0.7 for autosomes, p = 9 × 10⁻⁷, 60 pairs) but not in 78 vertebrate pairs (p = 0.92).
- **Vertebrate expansion from 0.2 to 5 Mb.** Not testable: the gene sample was too sparse, so we report 2–16 Mb. The predicted genome-wide excess over that curve did not appear in the median vertebrate pair.

### Robustness

Independent assemblies of the same species (816 species) measure technical noise. Congeners differed clearly more than replicates in plants, fungi, other animals, other insects and Lepidoptera where tested. In vertebrates the gap was small and not significant in the confirmation half (median 0.035 against 0.030, p = 0.10), so **low vertebrate C partly reflects measurement noise**.

Pooled C stayed between 0.59 and 0.72 under seven filters. Using one sequencing pipeline gave 0.67 (0.55–0.78). Among 377 lepidopteran pairs absent from the published data set, C was 0.81 (0.75–0.86).

## Discussion

Where genomes have diverged most in size, nearly all chromosomes have changed by a similar factor. That points to causes acting on the whole genome at once, such as transposition, silencing or deletion bias, rather than causes tied to particular chromosomes. It does not say which. The near-zero κ in Lepidoptera suggests why: if copies scatter widely, chromosomes behave like well-mixed populations that exchange transposable elements, and no chromosome runs away from the rest. **That reading is an interpretation, not a demonstration.** Selection on total genome size could also move chromosomes together.

A practical consequence, which we have not tested directly, is that one well-assembled chromosome should approximate the genome-size ratio of two related lepidopterans.

## Limitations

- Global matching is by size rank. Where homology was known, it recovered 53% of true specific variance; the correction overshoots by about half, so it understates C.
- The confirmation half shares species with the published Lepidoptera data, and all data come from one archive. It is a held-out sample, not an independent replication.
- The plan was internal and time-stamped, not registered externally. The exponent hypothesis was added after the exploration half.
- Global pairs use taxonomy rather than a dated tree. Pairs within a genus may share branches.
- Pairs needed equal autosome numbers, so lineages with frequent fusion and fission are under-represented. The exponent fit also excluded pairs with a rank-matched SD above 0.5.
- κ was estimated only in Lepidoptera, which have holocentric chromosomes.
- Assemblies collapse satellites. We did not check lengths against flow cytometry.

## Open questions

Is κ near zero in lineages with monocentric chromosomes? Do birds and mammals, whose genomes turn over without growing ([Kapusta et al. 2017](https://doi.org/10.1073/pnas.1616702114), not read in full), become concerted over deeper divergences? What sets the megabase scale of local co-expansion?

## Methods

**Data.** On 18 December 2026 we retrieved every eukaryotic reference assembly at chromosome or complete level from NCBI (10,169) through E-utilities, with the length and name of each chromosome. We removed organelles, unplaced sequence, sex and B chromosomes. Inclusion required at least five autosomes, at least 90% of sequence on chromosomes and contig N50 of at least 100 kb.

**Split.** Families were assigned to halves by a hash of the family name.

**Estimators.** For a pair with *n* matched chromosomes, zᵢ = ln(Lᵢᴮ/Lᵢᴬ), U is the mean of z and s² its variance. C = ⟨U² − s²/n⟩ / (⟨U² − s²/n⟩ + ⟨s²⟩) and Ψ = ⟨U²⟩/⟨s²/n⟩. θ is the slope through the origin of the log ratio of SDs of log length on the log ratio of geometric mean lengths. Estimates average 200 random pairings. Intervals resample genera, or families for vertebrates.

**Homology.** Lepidoptera used published Merian-element assignments, repeat densities, ortholog positions and phylogeny. Vertebrates used 800 random protein-coding genes per group, matched by symbol; chromosomes were paired when at least 80% of shared genes, and at least four, agreed in both directions.

**Scale analysis.** Windows spanned runs of consecutive orthologs in the same order in both species.

**Coverage.** Papers were read through full-text retrieval or an automatic summary of it; those marked "not read in full" were seen as abstracts or search extracts. Check exact quotations of their findings against the originals.

## Data and code

The accompanying archive holds all scripts, tables, the frozen plan and processed chromosome lengths with accessions. Lepidoptera data: Wright et al. 2024, [GitHub](https://github.com/charlottewright/Chromosome_evolution_Lepidoptera_MS). NCBI data are subject to the [NCBI policies](https://www.ncbi.nlm.nih.gov/home/about/policies/).
