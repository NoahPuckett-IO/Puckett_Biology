# Shifts in where DNA lies along chromosomes are shared by the chromosomes of a genome and inherited in animals and plants

*Manuscript draft, 22 December 2026. Analysis and first draft by Claude (Anthropic), an AI system, on public data. Human authors: [to be added]. Not peer reviewed. All code, data tables, frozen plans with hashes, failed tests and audits are in the accompanying archive.*

## Abstract

Related species differ in how their DNA is distributed between chromosome ends and chromosome interiors. We asked whether such differences belong to individual chromosomes or to the genome as a whole. For each pair of related species and each chromosome, we measured the shift in the lengths of conserved gene-to-gene regions along the chromosome, holding region length constant.

**Agreement across chromosomes.** In 15 data sets covering 447 pairs of animals and land plants, the chromosomes of a species pair shifted in the same direction more often than chance:

- 56% of chromosome pairs agreed in direction, and 60% in dense Ensembl maps, against 50% expected;
- six lineages were tested under analysis plans frozen before the data were seen, and all six passed;
- two independent assemblies of one species shared no shift (49% agreement);
- the agreement survived a null that preserves each pair's overall amount of change and its dependence on region length.

Between a third and a half of each chromosome's shift is shared by its genome, depending on how local clusters of change are counted.

**Inheritance.** Summarised as one number per species, a "placement index", the pattern behaves as an inherited trait:

- half of a genome predicts the other half (r = 0.74–0.91);
- gradual evolution on the species tree fits far better than no inheritance;
- in frozen tests, species were predicted from relatives in a different data set that shared no species, gene or chromosome with them (r = 0.74 in fishes, 0.67 in birds, 0.60 in mammals).

Part of the trait tracks region length (genome size) in birds.

**Limits.** In fungi the frozen test failed (−0.078, 17 pairs), with fungal shifts barely above noise. Whether the shared component is driven by DNA loss is not established: whole-genome alignments of 26 bird pairs passed a frozen test but are marginal against a calibrated null, and a frozen test in 11 mammal pairs failed. In the mammal alignments, net length did agree across chromosomes without any use of gene annotation (0.217, P = 0.0001). No mechanism is identified. We present the shared, inherited placement of DNA along chromosomes as a descriptive property of animal and plant genomes that is independent of genome size in most groups. Every analysis was performed by an AI system and awaits independent replication.

## Introduction

Chromosome ends and interiors differ. Near ends, GC content, gene density, repeats and recombination often differ from the rest of the chromosome (for example [Yamaguchi et al. 2023](https://doi.org/10.1101/gr.276840.122); [Haenel et al. 2018](https://doi.org/10.1111/mec.14699)). These features also evolve: repeats accumulate toward the ends of Lepidoptera chromosomes ([Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4)), and in *Heliconius* amplified regions shared by close relatives are more frequent near ends ([Seixas et al. 2021](https://doi.org/10.1093/gbe/evab069)). The rates of DNA gain and loss differ among lineages ([Kapusta et al. 2017](https://doi.org/10.1073/pnas.1616702114)) and among regions of one genome ([Hardison et al. 2003](https://doi.org/10.1101/gr.844103); [Buckley et al. 2018](https://doi.org/10.1371/journal.pcbi.1006091)).

Cytogeneticists long ago noticed that blocks of heterochromatin often sit at equivalent positions on all chromosomes of a species, and at different positions in other species. This is the "equilocal" distribution described from Heitz (1933) onward ([Schweizer & Loidl 1987](https://doi.org/10.1007/978-94-010-9166-4_7); [Guerra 2000](https://doi.org/10.1590/S1415-47572000000400049)). Plant karyotype studies showed that chromosomes of one genome tend to gain or lose DNA proportionally ([Seal & Rees 1982](https://doi.org/10.1038/hdy.1982.84); [Brandham & Doherty 1998](https://doi.org/10.1006/anbo.1998.0742)). These observations suggest that a genome may impose one placement pattern on all its chromosomes. They were made on stained blocks or whole chromosomes, mostly in plants, and were not tested statistically or placed on a phylogeny.

Here we ask a specific question. When two related species differ in where DNA lies between chromosome ends and interiors, do the differences agree across the chromosomes of the genome? And is the genome-wide component inherited? If so, a genome's chromosomes cannot be treated as independent replicates in studies of chromosome evolution, and "ends against interiors" becomes a trait that can be mapped on a tree like body size.

## Results

### A measure of placement shift

For a pair of related species we used conserved single-copy genes that are neighbours in both genomes. The regions between them are homologous and can be compared. For each chromosome, the log ratio of region lengths (species B over species A) was regressed on closeness to the chromosome end, with log region length as a covariate. The slope is the chromosome's **placement shift**. It is positive if B has relatively more DNA near the ends than A.

The measure needs no genome-wide average: a uniform expansion of one genome changes the intercept, not the slope. Shifts are standardised by their precision. Agreement across chromosomes is measured in two ways:

- the mean product of standardised shifts of different chromosomes of the same pair;
- the share of chromosome pairs whose shifts have the same sign.

Both are tested by flipping the signs of whole chromosomes at random (Methods).

Gene positions came from NCBI Gene (vertebrates, insects, plants, fungi, other invertebrates), published BUSCO tables (Lepidoptera; [Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4)) and Ensembl (dense mammal maps). Species pairs were the closest relatives, with no branch shared between pairs.

### The chromosomes of a species pair shift in the same direction

Agreement was found in every animal and land-plant data set we examined (Table 1; Figure 1; Figure 4a). Across 15 sets the chromosomes of a pair shifted the same way 56% of the time (51.9% in bird set 2 to 63% in amphibians; P < 0.05 in 14 of 15 sets). The result held:

- in 72 variants of the analysis (54.1–57.8%, all P ≤ 0.0001);
- when each of 92 taxonomic orders was counted once (57%, 55–60%);
- in dense Ensembl maps of 41 mammal pairs (60%, P < 0.0001).

**Table 1.** Agreement of placement shifts across chromosomes. Agreement is the precision-weighted coordination statistic, with one-sided sign-flip P. "80% detectable" is the agreement each set could detect with 80% power. "Without ends" repeats the test after removing regions within 10% of a chromosome end.

| Set | Pairs | Agreement | P | 80% detectable | Without ends (P) | Same-direction share |
|---|---|---|---|---|---|---|
| Butterflies, moths | 104 | 0.126 | <0.001 | 0.012 | 0.102 (<0.001) | 0.567 |
| Ray-finned fishes, set 1 | 48 | 0.106 | <0.001 | 0.022 | 0.039 (<0.001) | 0.557 |
| Ray-finned fishes, set 2 | 54 | 0.098 | <0.001 | 0.022 | 0.074 (<0.001) | 0.555 |
| Birds, set 1 | 28 | 0.034 | 0.001 | 0.025 | −0.015 (0.92) | 0.525 |
| Birds, set 2 | 27 | 0.016 | 0.038 | 0.022 | −0.003 (0.60) | 0.519 |
| Mammals, set 1 | 43 | 0.027 | 0.006 | 0.023 | 0.018 (0.038) | 0.542 |
| Mammals, set 2 | 24 | 0.134 | <0.001 | 0.030 | 0.004 (0.33) | 0.601 |
| Lizards, snakes | 7 | 0.200 | <0.001 | 0.075 | 0.244 (<0.001) | 0.615 |
| Reptiles, new species (frozen) | 15 | 0.089 | <0.001 | 0.047 | 0.015 (0.18) | 0.564 |
| Amphibians, set 1 | 7 | 0.168 | <0.001 | 0.093 | 0.039 (0.13) | 0.631 |
| Amphibians, new species (frozen) | 4 | 0.296 | <0.001 | 0.122 | 0.175 (0.005) | 0.587 |
| Sharks, rays (frozen) | 10 | 0.065 | <0.001 | 0.036 | 0.066 (<0.001) | 0.533 |
| Other insects (frozen) | 37 | 0.083 | 0.002 | 0.059 | 0.086 (0.002) | 0.563 |
| Other invertebrates (frozen) | 9 | 0.156 | 0.008 | 0.136 | 0.075 (0.096) | 0.560 |
| Flowering plants (frozen) | 30 | 0.157 | <0.001 | 0.057 | 0.131 (<0.001) | 0.594 |
| Mammals, dense Ensembl maps | 41 | 0.167 | <0.001 | 0.022 | 0.110 (<0.001) | 0.60 |
| *Same species, two assemblies (control)* | *12* | *−0.010* | *0.71* | *0.043* | *−0.005 (0.57)* | *0.49* |
| **Fungi (frozen; failed)** | **17** | **−0.078** | **0.97** | **0.112** | – | – |

**Six lineages were tested under frozen plans and all six passed.** Insects, flowering plants, sharks and rays, new reptiles, new amphibians and invertebrates were downloaded and tested after the plans were fixed and hashed.

**How much is shared.** A variance-component model puts the shared part of a chromosome's true shift at 20–74% by group. This depends on the assumed sampling noise, which an external audit showed to be underestimated. Estimates that need no noise model, from products of slopes measured on separate halves of each chromosome, give:

- 34% (28–41%) with alternating regions and 44% (37–51%) with blocks separated by a gap, over 15 groups;
- 34–52% in dense maps.

The shared variance is stable as the gap grows. Only the chromosome-specific part shrinks, as local clusters of change drop out. We therefore state the shared part as **a third to a half**, depending on whether local clusters count as chromosome-specific.

**Where along the chromosome.** With regions within 10% of an end removed, agreement remains in most well-sampled sets (Table 1). This includes the dense mammal maps (0.110, P = 0.0001), so the shift is generally a gradient, not only an end effect. It disappears in the sparse bird and mammal sets, which lose most of their leverage without the ends.

A frozen test of whether both ends of a chromosome take part did not decide (Q = 0.45, 95% interval −0.12 to 0.92). Dense maps (Q = 1.17) and moths (Q = 1.97) favour both ends. In plants the gene-poor end carries most of the shift (P = 0.0004).

### The agreement is not assembly, annotation or sequencing-centre error

An error tied to chromosome ends would hit all chromosomes of one genome together. We tested this directly:

- **Two assemblies of one species** (12 pairs: mouse strains; breeds or close forms of pig, cattle, duck and dog) share no shift: −0.012 to 0.020, all P > 0.13; sign agreement 49%. The same maps give 0.157 between species.
- **Two annotation sources.** Shifts of one chromosome from NCBI predict shifts of other chromosomes from Ensembl (0.10, P = 0.0002).
- **Assembly quality.** Contig length and assembly year do not explain the result.
- **Sequencing centre.** Species predicted only from species sequenced by other centres keep the inheritance result in all six vertebrate sets (r = 0.47–0.69, all P ≤ 0.002).

Older assemblies carry a little shared error (0.046, P = 0.002). In birds and the first mammal set, the shared signal between close relatives is no larger than that error. Those pairs therefore do not establish the effect on their own.

**An amount-preserving null.** A lesson from our alignment analysis (below) is that a genome-wide difference in amount, interacting with a covariate that varies with position, can imitate coordination. We therefore built a null that keeps, within each species pair:

- the overall amount of change;
- any dependence of change on region length (including non-linear dependence, as when long repeat-rich regions expand more);
- the real noise and each chromosome's positions.

Region-length ratios were permuted within quintiles of region length, across chromosomes and positions; only a link between change and position is destroyed. The null centres near zero in every set (−0.005 to 0.007), unlike the loss null in birds, and the observed agreement exceeds every permutation, or all but one, in all 15 animal and plant sets; fungi remain inside it (Table 2).

**Table 2.** Observed agreement against the amount-preserving null (`160_amount_null.py`; 100 permutations per set, 50 for Lepidoptera).

| Set | Observed | Null mean | Null 95th percentile | P |
|---|---|---|---|---|
| Butterflies, moths | 0.148 | −0.001 | 0.008 | 0.02 (all 50 below) |
| Fishes, set 1 / set 2 | 0.125 / 0.112 | 0.000 / 0.002 | 0.013 / 0.016 | ≤0.01 / ≤0.01 |
| Birds, set 1 / set 2 | 0.074 / 0.031 | 0.000 / 0.000 | 0.024 / 0.019 | ≤0.01 / ≤0.01 |
| Mammals, set 1 / set 2 | 0.041 / 0.163 | −0.001 / −0.001 | 0.016 / 0.024 | ≤0.01 / ≤0.01 |
| Lizards, snakes | 0.235 | −0.001 | 0.065 | ≤0.01 |
| Reptiles, new species | 0.089 | 0.001 | 0.032 | ≤0.01 |
| Amphibians, set 1 / set 3 | 0.154 / 0.296 | 0.007 / 0.003 | 0.082 / 0.100 | 0.02 / ≤0.01 |
| Sharks, rays | 0.065 | −0.001 | 0.027 | ≤0.01 |
| Other insects | 0.099 | 0.001 | 0.046 | ≤0.01 |
| Other invertebrates | 0.156 | −0.005 | 0.081 | ≤0.01 |
| Flowering plants | 0.193 | 0.002 | 0.041 | ≤0.01 |
| **Fungi** | **−0.078** | −0.003 | 0.091 | 0.98 |

Here "observed" is the coordination of standardised shifts (shift divided by its standard error and a pair-level spread), the statistic of our earlier group tables; Table 1 uses the unstandardised precision-weighted slope. Both lead to the same conclusions.

### Placement is an inherited trait of the genome

We summarised each species by a **placement index**: the slope, over the whole genome, of relative region length on closeness to the chromosome end, holding region length constant (Figure 2).

- **One genome, one number.** Half of the chromosomes predict the other half: r = 0.91 in moths, 0.74 and 0.90 in fishes, 0.80 and 0.81 in birds, 0.75 and 0.80 in mammals.
- **It follows the tree.** Brownian motion on published trees beats "no inheritance" by 42–186 AIC units in all seven sets with trees. With each species left out in turn, its relatives explain 51–85% of the variance.
- **Frozen prediction across data sets.** The second data sets of fishes, birds and mammals share no species and no gene with the first. A frozen test predicted their indices from relatives in the first set, using different chromosomes for predictor and target: r = 0.74 (P = 0.003), 0.67 (P = 0.007) and 0.60 (P = 0.002). With shuffled positions the predictions were near zero.
- **Without genes.** An alignment-based index of 25 bird species, made from whole-genome alignment nets and no gene annotation, agrees with the gene-based index (r = 0.88 and 0.79). It is itself inherited across chromosome halves (r = 0.61, P = 0.0005; 0.64 in never-used species). This holds when the tree weight is re-estimated in every permutation (P = 0.001). In mammals the same frozen test did not pass (22 species; Holm P = 0.065; see below).

**Genome size explains part of it, unevenly.** In birds, species with longer regions hold relatively more DNA near the ends: a 1% lengthening of regions is about 1.4% at the ends and 0.6% at centres. This accounts for about a third of the index's evolution.

Within data sets, inheritance beyond region length, chromosome number and contig length remains in six of seven sets. It fails in bird set 2 (r = 0.02, P = 0.38). Across data sets the answer depends on how size is removed:

- partial correlation: P = 0.003, 0.03 and 0.003 in fishes, birds and mammals;
- residualising before prediction: P = 0.22, 0.08 and 0.06.

Large shifts are not a separate class of events. A heavy-tailed continuum predicts left-out groups better than a two-class model in all four comparisons. Comparisons of living species cannot show when a shift arose, nor whether chromosomes changed simultaneously.

### Exceptions: fungi and birds

**Fungi.** A frozen test in 17 fungal pairs (120 chromosomes) failed. Agreement was −0.078 (one-sided P = 0.97), half a genome did not predict the other (r = −0.10), and the shared part was 2% (0–70%). Fungal shifts are small and barely above noise: only 8.8% of fungal chromosomes have |t| > 2, against 8–48% in the other sets (Figure 4b). Given that size, the planned power was about 26%.

Afterwards we asked whether the negative value is itself meaningful:

- 15 of 17 pairs contribute negatively, against 10.9 expected under the null (P = 0.026, post hoc);
- the two-sided P is 0.08 against both sign flips and a pipeline-calibrated null (positions permuted within chromosomes; null centre 0.004);
- no single pair drives it (leave-one-out range −0.098 to −0.072).

Fungal genomes in our sample have few chromosomes (median 7), few traceable regions per chromosome (median 10), and frequent rearrangement. Rearrangement breaks the neighbour relations our measure needs (see e.g. [Quenu et al. 2022](https://doi.org/10.3390/jof8070670)). **We conclude that the trait is not detected in fungi; a weak opposite tendency is possible but unconfirmed.** The claim is limited to animals and land plants.

**Birds** carry the weakest signal (0.016–0.034). That is close to the 80% detectable value, absent without end windows, not confirmed by our second program, and in set 2 not separable from size.

### Is the shared component DNA loss?

Gene-based regions show net change only. We froze a test on UCSC whole-genome alignment nets of 52 bird genomes against chicken (galGal6): 26 usable sister pairs, 16 chromosomes, five 1-Mb windows per chromosome. For each window we counted bases lost in each sister lineage, separate from bases gained. Two assemblies each of dog, mouse and rat aligned to human served as same-species controls.

Loss placement agreed across chromosomes (0.049, P = 0.0057, Holm-corrected pass), with a clean loss control (−0.058, P = 0.81). Gain also passed (0.055, P = 0.0013) but follows assembly fragmentation (r = 0.82) and is probably artefactual. Net length passed, but its control failed (0.137, P = 0.039). That failure is driven by the mouse pair, whose window differences are almost all exactly zero.

Subsequent analyses weaken the loss result (Figure 4c):

1. It is carried by the outermost window at one end of the chicken chromosomes (0.072 against 0.006 at the other end, matched chromosomes) and by few pairs. The top three pairs supply 77% of the statistic.
2. A pure difference in loss *rate* between the two lineages of a pair can produce coordination on its own: 0.099 with no noise. It does so through the pseudocount in the log ratio and position-dependent local totals. Against a calibrated null that keeps each pair's totals, noise and rate difference and permutes only the share of loss among windows of similar total, W2 has P = 0.033–0.073; without a pseudocount, P = 0.088.
3. GC-rich ends, where short-read bird assemblies often miss sequence ([Peona et al. 2018](https://doi.org/10.1111/1755-0998.12933); [Kim et al. 2022](https://doi.org/10.1186/s13059-022-02765-0)), do not explain it. Both ends are GC-rich, but only one carries the signal, and across chromosomes the loss shift goes against the GC shift (r = −0.43, P = 0.09). Assembly fragmentation and unknown bases explain no more than randomly permuted covariates do.

**A frozen test in mammals failed.** We used UCSC alignments of 22 mammal genomes (11 pairs) to human, on all 22 autosomes, under a plan and an addendum hashed before any test genome was downloaded. The same-species controls were clean (loss −0.008, P = 0.49; terminal contrast −0.058, P = 0.87). The three primary predictions had raw P values of 0.022 (loss agreement, 0.051), 0.024 (terminal loss contrast, 0.067) and 0.038 (inheritance of the alignment index), but none passed the Holm correction fixed in advance (all 0.065). One pair, horse and pig, supplies 96% of the loss statistic; without it agreement is 0.002 (P = 0.41). With 11 pairs the test had low power, and the interval (−0.013 to 0.161) does not exclude an effect of bird size.

**DNA loss is therefore not supported as the shared component**: marginal in birds, failed in mammals.

**Net length does agree in mammals, without genes.** In the same alignments, net length shifts agreed across chromosomes (0.217, 0.090 to 0.357, P = 0.0001; 61% same direction), with a clean control (0.001, P = 0.39). No single pair drives this (leave-one-out 0.171–0.244), and it exceeds a null that scrambles window positions (P = 0.001). The alignment-based index matched the gene-based one across 19 species (r = 0.80, P = 0.0002; r = 0.73, P = 0.11 for differences within pairs). Net agreement was reported under the plan without a pass criterion, so we treat it as supporting evidence that the pattern does not depend on gene annotation. Unknown bases also differ in a way shared across chromosomes, though the net shifts do not track them.

### What does not explain it

Several candidate mechanisms were tested and not supported:

- **Recent repeats at the end that grew** (frozen R1–R3): failed, with power 36–74%.
- **Recombination as a common driver of GC and length** (frozen G2): failed.
- **Two global rates of gain and loss acting on one landscape shared by all species** (frozen D1–D3): failed.
- **Recombination via chromosome length:** not seen (ρ = 0.035).
- **Selection varying with population size via body mass:** opposite sign (r = −0.39).

Introns and intergenic gaps shift together across chromosomes in vertebrates (251 pairs, ρ = 0.46; frozen replication P = 0.045). Base composition shifts in step across chromosomes (frozen G1) but independently of length. Most size change is local, shared between neighbours and fading within about 1% of the genome.

## Discussion

The central observation is simple. When related animals or plants differ in where DNA lies between chromosome ends and interiors, all their chromosomes tend to differ in the same direction. The genome-wide component of the difference behaves like an inherited trait. It survived:

- six frozen tests in lineages not used to form the hypothesis;
- same-species assembly controls;
- two annotation sources and sequencing-centre controls;
- a null preserving the amount of change;
- a second program written independently of the first.

**What is new and what is not.** That genomes may place repetitive DNA consistently across chromosomes is old cytogenetic knowledge (equilocal heterochromatin), as are proportional size change of chromosomes and the distinctiveness of chromosome ends. To our knowledge, three things are new:

- the test of whether *differences between related species* coincide across chromosomes;
- its measurement for the ordinary DNA between genes in many lineages;
- the demonstration that a genome-wide placement index can be predicted from relatives across independent data sets.

Our search for prior art was extensive but finite (archive: `10_Literature_and_Novelty`). The nearest observations are genome expansions concentrated near the ends of *Heliconius* chromosomes ([Seixas et al. 2021](https://doi.org/10.1093/gbe/evab069)), repeat profiles along Lepidoptera chromosomes ([Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4)), and length-dependent chromosome architecture in vertebrates and sharks ([Yamaguchi et al. 2023](https://doi.org/10.1101/gr.276840.122); [Kuraku et al. 2026](https://doi.org/10.1101/gr.281149.125)).

**Why it matters.** Chromosomes of one genome are often used as replicates, for example in studies of recombination, chromosome size or repeat accumulation. Our results show that a third to a half of their end-versus-interior change is common to the genome. Such analyses should model a genome-level component. The placement index also offers a new comparative trait, with a measurable phylogenetic signal, for testing hypotheses about genome architecture.

**What we cannot say.** We do not know the mechanism. Plausible candidates include:

- lineage-specific landscapes of deletion;
- shifts in recombination toward or away from ends;
- centromere or telomere dynamics;
- repeat activity with position preferences.

Our tests of the simplest versions failed or lacked power. DNA loss specifically is marginal in birds and failed a frozen test in mammals. The effect is absent or undetectable in fungi. Effect sizes vary tenfold among groups, and the reason for that variation is unknown.

**Limitations.**

- All analyses were done by one AI system and have not been repeated by others.
- Frozen plans were time-stamped only on the analysing machine.
- Region lengths are measured between annotated genes and exclude rearranged segments.
- Most bird and many other genomes are short-read assemblies.
- Inheritance models assume published trees, and the size-adjusted results depend on how size is removed.

These points, every failed prediction and every withdrawn claim are listed in the supplementary archive.

## Methods (summary; full detail and code in the archive)

**Data.** Gene coordinates and descriptions from NCBI Gene (E-utilities), BUSCO positions for Lepidoptera (Wright et al. 2024) and Ensembl release 116 BioMart (dense maps). Chromosome-level assemblies only. Single-copy genes were matched by symbol or description across a pair.

**Trees.** Lepidoptera (Wright et al. 2024); fishes ([Rabosky et al. 2018](https://doi.org/10.1038/s41586-018-0273-1)); birds ([Claramunt et al. 2025](https://doi.org/10.1016/j.cub.2025.07.004)); mammals ([Upham et al. 2019](https://doi.org/10.1371/journal.pbio.3000494)). For other groups, pairs are taken from the NCBI taxonomy, one pair per node.

**Regions and shifts.** Regions lie between neighbouring shared genes that are neighbours in both species. For each chromosome with at least 8 regions, z = log(length in B) − log(length in A), clipped at its 5th and 95th percentiles, is regressed on centred log length and x = 1 − 2u, where u is the distance to the nearest end as a fraction of chromosome length (averaged over the two species). Shifts are standardised by √(sampling variance + a pair-level spread term), with a floor.

**Agreement.** The statistic is Σ_pairs [(Σ_c z_c)² − Σ_c z_c²]/(n−1), divided by the number of chromosomes, on shifts scaled to unit root-mean-square within each pair. Direction agreement is 1 − 2k(n−k)/(n(n−1)). Nulls flip the signs of individual chromosomes independently; P values are one-sided unless stated. Power for "80% detectable" is 2.49 × the null standard deviation (normal approximation).

**Amount-preserving null.** Within each pair, z is permuted among regions in the same quintile of log region length, across chromosomes and positions; the statistic is recomputed (`160_amount_null.py`).

**Shared part.** Restricted maximum likelihood with shared and chromosome-specific variances, and design-weighted noise-free estimators from split halves (alternating regions; blocks with gaps).

**Placement index and inheritance.** The index is the genome-wide slope of relative region length on closeness to the end, with standard errors from leaving out one chromosome at a time. Inheritance was tested by:

- Brownian motion against star models on the trees;
- leave-one-out prediction;
- frozen cross-data-set prediction with different species, genes and chromosomes, with nulls simulated on the tree.

**Alignments.** UCSC netAlign nets (level-1 fills, level-2 gaps) in 1-Mb windows at relative positions 0, ¼, ½, ¾ and 1. Loss and gain are assigned to each sister by parsimony with the reference. Calibrated nulls permute loss shares within pair and strata of local total (`155`).

**Frozen plans.** Each plan was written, and hashed together with its scripts (SHA-256), before the data it tested were downloaded or opened. Outcomes, including failures, were reported in full. Addenda were written and hashed before outcomes. Hashes are in `08_Independent_Validation`.

**Software.** Python 3 (numpy, pandas, scipy, matplotlib). A second program in JavaScript was written from the claims, not the code.

## Data and code availability

All gene-position tables, derived tables, scripts, frozen plans with hashes, audits and responses are in the supplementary archive (`Biology_Findings_Final.zip`; to be deposited with a DOI). Third-party trees and BUSCO tables are fetched by `05_Data_and_Provenance/fetch_external.sh`. Raw UCSC nets are not redistributed; the window tables derived from them are included.

## Use of AI

The analyses, code, figures and first draft were produced by Claude (Anthropic) working on public data, at the direction of [name]. A second AI system (ChatGPT) audited part of the archive. No human has yet independently replicated the analyses. [Authors] take responsibility for the content.

## Figures

![Figure 1](../07_Figures_and_Visualizations/figure_E_shared_shift.png)

**Figure 1. Chromosomes of a species pair shift together.**

- **a**, Correlation of shifts between chromosomes, in previously used and never-used lineages.
- **b**, The same by region length, between species and between two assemblies of one species.
- **c**, Change along chromosomes in four pairs with large shifts.
- **d**, Sizes of shared shifts against a steady share.
- **e**, Gene lengths against gaps.
- **f**, Base composition against region length.

![Figure 2](../07_Figures_and_Visualizations/figure_F_inherited_placement.png)

**Figure 2. Placement is an inherited trait.**

- **a**, Index from one random half of the chromosomes against the other half; each point is a species.
- **b**, Index of species in the second data sets against the prediction from relatives in the first.
- **c**, Share of a chromosome's shift common to the genome, with 95% intervals; the diamond is the failed frozen test in fungi.
- **d**, Prediction across data sets under stricter conditions.
- **e**, **f**, Index against region length on other chromosomes, in birds and moths.

![Figure 3](../07_Figures_and_Visualizations/figure_G_robustness_and_alignments.png)

**Figure 3. Robustness and alignments.**

- **a**, Shared part per group under the variance model: our program, the external audit's program, and the audit's program on our genes.
- **b**, Direction agreement by group.
- **c**, Shared part without a noise model, as the gap between halves grows.
- **d**, Direction agreement in 72 analyses, and in dense maps between species and within one species.
- **e**, Frozen bird alignment test with same-species controls.
- **f**, Alignment index against gene-based index.

![Figure 4](../07_Figures_and_Visualizations/figure_J_final_attacks.png)

**Figure 4. Final attacks and exceptions.**

- **a**, Observed agreement and the amount-preserving null (mean and 95th percentile) per set.
- **b**, Share of chromosomes whose shift exceeds twice its standard error, per set.
- **c**, The bird loss statistic W2 against calibrated nulls.

## References

- Brandham, Doherty (1998). Genome size variation in the Aloaceae, an angiosperm family displaying karyotypic orthoselection. *Annals of Botany*. [10.1006/anbo.1998.0742](https://doi.org/10.1006/anbo.1998.0742)
- Buckley, Kortschak, Adelson (2018). Divergent genome evolution caused by regional variation in DNA gain and loss between human and mouse. *PLOS Computational Biology*. [10.1371/journal.pcbi.1006091](https://doi.org/10.1371/journal.pcbi.1006091)
- Claramunt, Sheard, Brown et al. (2025). A new time tree of birds reveals the interplay between dispersal, geographic range size, and diversification. *Current Biology*. [10.1016/j.cub.2025.07.004](https://doi.org/10.1016/j.cub.2025.07.004)
- Guerra (2000). Patterns of heterochromatin distribution in plant chromosomes. *Genetics and Molecular Biology*. [10.1590/S1415-47572000000400049](https://doi.org/10.1590/S1415-47572000000400049)
- Haenel, Laurentino, Roesti, Berner (2018). Meta-analysis of chromosome-scale crossover rate variation in eukaryotes and its significance to evolutionary genomics. *Molecular Ecology*. [10.1111/mec.14699](https://doi.org/10.1111/mec.14699)
- Hardison, Roskin, Yang et al. (2003). Covariation in frequencies of substitution, deletion, transposition, and recombination during eutherian evolution. *Genome Research* 13: 13–26. [10.1101/gr.844103](https://doi.org/10.1101/gr.844103)
- Kapusta, Suh, Feschotte (2017). Dynamics of genome size evolution in birds and mammals. *PNAS* 114: E1460–E1469. [10.1073/pnas.1616702114](https://doi.org/10.1073/pnas.1616702114)
- Kim, Lee, Ko et al. (2022). False gene and chromosome losses in genome assemblies caused by GC content variation and repeats. *Genome Biology*. [10.1186/s13059-022-02765-0](https://doi.org/10.1186/s13059-022-02765-0)
- Kuraku et al. (2026). Tracing genome size dynamics in sharks and rays with inclusive sequence analysis by the Squalomix Consortium. *Genome Research* 36: 1708. [10.1101/gr.281149.125](https://doi.org/10.1101/gr.281149.125)
- Peona, Weissensteiner, Suh (2018). How complete are "complete" genome assemblies? An avian perspective. *Molecular Ecology Resources*. [10.1111/1755-0998.12933](https://doi.org/10.1111/1755-0998.12933)
- Quenu, Treindl, Lee et al. (2022). Telomere-to-telomere genome sequences across a single genus reveal highly variable chromosome rearrangement rates but absolute stasis of chromosome number. *Journal of Fungi* 8: 670. [10.3390/jof8070670](https://doi.org/10.3390/jof8070670)
- Rabosky, Chang, Title et al. (2018). An inverse latitudinal gradient in speciation rate for marine fishes. *Nature* 559: 392–395. [10.1038/s41586-018-0273-1](https://doi.org/10.1038/s41586-018-0273-1)
- Schweizer, Loidl (1987). A model for heterochromatin dispersion and the evolution of C-band patterns. *Chromosomes Today*. [10.1007/978-94-010-9166-4_7](https://doi.org/10.1007/978-94-010-9166-4_7)
- Seal, Rees (1982). The distribution of quantitative DNA changes associated with the evolution of diploid Festuceae. *Heredity*. [10.1038/hdy.1982.84](https://doi.org/10.1038/hdy.1982.84)
- Seixas, Edelman, Mallet (2021). Synteny-based genome assembly for 16 species of *Heliconius* butterflies, and an assessment of structural variation across the genus. *Genome Biology and Evolution* 13: evab069. [10.1093/gbe/evab069](https://doi.org/10.1093/gbe/evab069)
- Upham, Esselstyn, Jetz (2019). Inferring the mammal tree: species-level sets of phylogenies for questions in ecology, evolution, and conservation. *PLOS Biology* 17: e3000494. [10.1371/journal.pbio.3000494](https://doi.org/10.1371/journal.pbio.3000494)
- Wright, Stevens, Mackintosh et al. (2024). Comparative genomics reveals the dynamics of chromosome evolution in Lepidoptera. *Nature Ecology & Evolution* 8: 777–790. [10.1038/s41559-024-02329-4](https://doi.org/10.1038/s41559-024-02329-4)
- Yamaguchi, Uno, Kadota et al. (2023). Elasmobranch genome sequencing reveals evolutionary trends of vertebrate karyotype organization. *Genome Research* 33: 1527–1540. [10.1101/gr.276840.122](https://doi.org/10.1101/gr.276840.122)
