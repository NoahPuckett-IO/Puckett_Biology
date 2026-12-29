# Chromosome ends and middles gain and lose DNA in step across the genome

*Draft, 20 December 2026. Analysis and text by Claude (Anthropic). Not peer reviewed. It replaces "Chromosomes are not the unit on which genome size evolves"; section 5 says why.*

## Abstract

Genome size differs widely between related species, yet we know little about how the change is spread along chromosomes. We followed the lengths of conserved gene-to-gene regions in 370 pairs of related species: butterflies and moths, other insects, fishes, birds, mammals, amphibians and land plants. For each pair of related species, we asked whether different chromosomes share the same *internal* shift: ends growing relative to middles, or the reverse. The comparison uses no genome-wide average, so species size cancels and no two chromosomes share data.

The shifts coincide. Correlations between chromosomes were 0.02 to 0.11 in butterflies and moths, fishes, birds and mammals, after removing the effect of region length. Planned tests in groups whose data had not been used for this confirmed it in other insects (0.08, P = 0.0008), amphibians (0.17, P = 0.0007) and land plants (0.16, P = 0.0001). The pattern survives in long-read-grade assemblies and does not follow assembly quality. In moths and butterflies it is a gradient along the chromosome, not only a feature of the tips.

Fused moth chromosomes show what matters there: regions follow where they lie *now*, not where they lay before the fusion. The same test in fishes and birds was planned in advance and **failed**.

The shared part is small. It predicts about 10 to 13% of end-versus-middle differences in fishes and Lepidoptera, under 5% elsewhere, and 2% or less of change in single regions. Most change is local.

## Why this matters

Regions of a genome differ in how fast they change ([Hardison et al. 2003](https://doi.org/10.1101/gr.844103)), and repeats crowd toward chromosome ends in Lepidoptera ([Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4)). In *Heliconius*, amplified regions are more frequent toward the ends ([Seixas et al. 2021](https://doi.org/10.1093/gbe/evab069)). Those are statements about *where* change is common. We ask something else: when one lineage shifts DNA toward its chromosome ends, does it do so on **all** chromosomes at once? A fixed landscape of fast and slow regions does not imply this.

## Results

### 1. The internal shift of a chromosome is shared with other chromosomes

Take two related species and one chromosome. Regress the log ratio of region lengths on closeness to the chromosome end. The slope is that chromosome's shift. If chromosomes changed independently, slopes of different chromosomes would be unrelated, and flipping their signs at random would change nothing. We used species pairs that share no branch of the tree.

![Coordination](../07_Figures_and_Visualizations/figure_D_coordination.png)

**Figure 1.** **a**, Correlation of the end-versus-middle shift between different chromosomes, with 95% intervals over species pairs. Region length is held constant inside each chromosome. Diamonds: tests planned in advance. **b**, The shared pattern along the chromosome in the two datasets where it predicts held-out data. **c**, Fused chromosomes: response to the shift measured on unfused chromosomes, by current and by ancestral position. Dotted line: full response. **d**, Variance predicted for one chromosome from the others.

| Group | Pairs | Position shift | P | Region-length shift | P |
|---|---|---|---|---|---|
| Butterflies and moths | 101 | 0.111 (0.079–0.142) | 0.001 | 0.295 (0.243–0.350) | 0.001 |
| Fishes | 31 | 0.030 (−0.005 to 0.070) | 0.020 | 0.035 (−0.006 to 0.090) | 0.006 |
| Fishes, set 2 | 39 | 0.063 (0.020–0.109) | 0.001 | 0.102 (0.045–0.162) | 0.001 |
| Birds | 28 | 0.028 (−0.002 to 0.060) | 0.009 | 0.030 (0.002–0.061) | 0.015 |
| Birds, set 2 | 27 | 0.020 (−0.002 to 0.050) | 0.023 | 0.043 (0.017–0.074) | 0.001 |
| Mammals | 44 | 0.029 (0.007–0.054) | 0.003 | 0.031 (0.002–0.065) | 0.001 |
| Mammals, set 2 | 26 | 0.059 (0.010–0.125) | 0.001 | 0.043 (0.001–0.097) | 0.001 |
| **Insects (planned)** | 37 | 0.080 (0.022–0.144) | 0.0008 | 0.155 (0.069–0.259) | 0.0001 |
| **Amphibians (planned)** | 7 | 0.168 (0.004–0.333) | 0.0007 | 0.078 (−0.039 to 0.239) | 0.035 |
| **Land plants (planned)** | 30 | 0.157 (0.059–0.261) | 0.0001 | 0.213 (0.108–0.340) | 0.0001 |

Intervals resample species pairs. P values flip signs of chromosomes (1,000 flips, smallest possible 0.001; 10,000 in planned tests). Where an interval touches zero but P is small, a few pairs carry much of the signal.

A second shift is shared as well: long regions gain or lose relative to short ones, on all chromosomes together. It is the stronger of the two in Lepidoptera.

### 2. Scaling and assembly quality do not explain it; region length explains part

- **Scaling.** The test uses differences inside chromosomes, so there is no shared denominator.
- **Region length.** Regions near ends differ in length, and length matters. When we simply matched ends and middles by length, the effect stayed in Lepidoptera, fish set 2, bird set 2 and mammal set 2 (0.03 to 0.12), and **vanished in the first fish, bird and mammal sets** (0.007, −0.013, 0.003). The regression in the table uses more data and keeps a small effect in all. The evidence in those three sets is weak.
- **Assembly quality.** Poor assemblies lose repeats, which might shorten all ends at once. But the shift did not track the difference in contig length between the two species in any group (all P > 0.06). Keeping only species with contig N50 of 1 Mb or more left the result unchanged.
- **The planned groups.** Length matching kept the effect in plants (0.16, 0.06–0.29) and insects (0.10, 0.02–0.20). In amphibians it fell to 0.09 (−0.02 to 0.22). Dropping any one species pair left at least 0.07 in insects, 0.09 in amphibians and 0.13 in plants. No link with contig length (all P > 0.2).
- **Random labels.** Splitting regions at random gave nothing (−0.011 to 0.015, all P > 0.09).
- **Second program.** A separate implementation that builds regions pair by pair gave the same verdict in all seven datasets, including the first three (0.02 to 0.12, P ≤ 0.02).

### 3. A gradient in Lepidoptera and fishes

In Lepidoptera and fish set 2, one shared pattern runs from the end to the centre and changes sign about a fifth of the way in. Fitted on half of the species pairs, it reduced error in the other half by 39% and 25%. An effect limited to the outermost sixteenth of the chromosome did worse (27% and 4%). Lepidoptera showed a clear second pattern, so one gradient is not the whole story. In the other sets, none of the patterns predicted held-out pairs well, except an end effect in mammal set 2.

**Chromosome size matters in Lepidoptera only.** We split the chromosomes of each species pair into a larger and a smaller half and compared their mean shifts. In Lepidoptera the halves agreed (0.16, 0.04–0.30), but less than random halves did (0.39; none of 300 random splits was as low). So large and small moth chromosomes follow partly different shifts. Elsewhere, agreement between size halves was in the range of random halves (0.07 to 0.39), or above it in bird set 2 (0.34 against 0.15). This check was exploratory.

This argues against one simple cause. Ends of different human chromosomes exchange sequence ([Guarracino et al. 2026](https://doi.org/10.64898/2026.07.10.737660), abstract read), which could tie ends together. Exchange among tips does not explain a gradient that reaches the interior.

### 4. Fused moth chromosomes follow current position

Lepidoptera have no localised centromere, so position there means distance from the ends. When two ancestral chromosomes fuse, two ends become interior. We took 141 fused chromosomes carried by both members of a species pair (86 pairs, 24 kinds of fusion). Their regions followed the genome-wide shift by **current** position (response 1.86, 1.60–2.22) and not by **ancestral** position (0.07, −0.28 to 0.43). The old M17+M20 fusion and all other fusions gave the same answer (1.85 and 1.88).

As a control, we cut 2,478 unfused chromosomes into two pretend blocks. They responded to current position (1.26, 1.10–1.40) and not to the pretend ancestral one (0.01). So the method does not create the contrast. Dropping any pair or fusion type changed little.

This analysis was exploratory. It fits the finding of [Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4) that repeat density in older fusions drifts to the level expected for the new length.

**It did not extend to vertebrates.** We froze the same test for 110 fused chromosomes in fishes and birds. Neither position mattered clearly: current 0.20 (−0.45 to 0.86, P = 0.27), ancestral 0.12 (−0.51 to 0.71). The interval was wider than we had planned for, so the question stays open there.

### 5. Is chromosome size regulated? What the data can and cannot say

An earlier version of this paper said that chromosomes "are not the unit" of change and that no regulation is needed. That was too strong. We now ask how much compensation the data still allow.

We simulated change on the real regions and trees, cancelled a set share of each chromosome's net change elsewhere on it, and asked which shares could still give a variance ratio as high as observed.

| Dataset | Observed variance ratio | Smallest cancelled share that can be excluded | Chance of detecting a 50% share with our interval rule |
|---|---|---|---|
| Fishes | 0.91 | 50% (30% is compatible) | 100% |
| Fishes, set 2 | 1.03 | 20% | 100% |
| Birds | 1.08 | 30% | 90% |
| Birds, set 2 | 1.70 | any (shared excess instead) | 98% |
| Mammals | 1.06 | 20% | 32% |
| Mammals, set 2 | 1.18 | any (shared excess instead) | 55% |

Forty simulations per cell, so each limit is approximate. In mammals the rule used before had poor power, and "no compensation detected" meant little.

The measure sees only the **net** effect. A chromosome-wide driver, which birds, squamates and Lepidoptera show signs of, could hide compensation of equal size. The right conclusion is limited: *we see no net compensation that repeats, and can exclude strong forms in some groups. We have not shown that regulation is absent.*

![Local sharing](../07_Figures_and_Visualizations/figure_A_local_not_chromosomal.png)

**Figure 2.** **a**, Correlation of relative size change between regions on the same chromosome, by distance. Dotted line: 1% of the genome. **b**, Variance of whole-chromosome change divided by that expected from local sharing alone, with 95% intervals. Crosses: median when half of each chromosome's net change is cancelled (simulated for the first vertebrate sets only). Open symbols: second sets of species.

What stands from the earlier version, with frozen replication in new species:

- Size change is shared between neighbouring regions (correlation 0.20 to 0.51) and fades with distance.
- In fishes, mammals and Lepidoptera, little is shared beyond about 1% of the genome on the same chromosome.
- Relative region size levels off over time in Lepidoptera. Vertebrate regions drift, in tests able to find half-lives up to about half the tree's depth.

### 6. Scorecard for planned tests in this round

| Plan | Prediction | Result |
|---|---|---|
| Other groups | O1 insects, position | **Passed** (P = 0.0008) |
| | O2 amphibians, position | **Passed** (P = 0.0007) |
| | O3 region length, both groups | **Passed** (P = 0.0001 and 0.035) |
| Fusions | F1 fishes and birds follow current position | **Failed** (P = 0.27) |
| | F2 current above ancestral, ancestral near zero | Not met: the two cannot be told apart |
| Land plants | P1 position | **Passed** (P = 0.0001) |
| | P2 region length | **Passed** (P = 0.0001) |
| | P3 random labels show nothing | **Passed** (−0.014, P = 0.74) |
| | P4 growth falls mainly in the middles (negative link) | **Failed**: right direction, not significant (rho −0.23, P = 0.11) |

Earlier frozen tests, passed and failed, are listed in `CLAIMS_LEDGER.md` and `08_Independent_Validation`.

## A framework, and how far the data support it

Let the change in region *r* on chromosome *c* along a lineage be

$$\Delta(r,c)=g+\lambda\,\mathrm{length}(r)+\pi\,\mathrm{position}(r)+\mathrm{local}(r,c)+\mathrm{own}(r),$$

where $g$, $\lambda$ and $\pi$ belong to the lineage and are common to all chromosomes.

| Part | Evidence | Support |
|---|---|---|
| *g*, overall growth | Definition | – |
| λ and π, shared shifts | Section 1 | **Good** that they exist; small in size |
| *local*, shared by neighbours | Decay with distance, repeated in new species | **Good** |
| Levelling off of region size | Lepidoptera only | **Partial** |
| π is separate from g | In Lepidoptera, shift and growth are unrelated (rho −0.10, P = 0.34), and in plants not clearly related (−0.23). In birds they go together (0.70), less so in new birds (0.34, P = 0.08) | **Partial.** One "growth dial" is not enough in Lepidoptera |
| Stable chromosome proportions follow from averaging many regions | Follows from the terms above | **Consistent, not proved** |

So genome size has at least two things to vary in Lepidoptera: *how much* DNA is gained or lost, and *where on every chromosome* it goes.

**Do existing theories explain it?** A change in repeat activity acting on a fixed landscape predicts that shift and growth go together. That fits birds and fails in Lepidoptera. Plant theory puts growth mainly near centromeres; our planned test of that link was not significant. Recombination is linked to DNA loss ([Nam & Ellegren 2012](https://doi.org/10.1371/journal.pgen.1002680)), so genome-wide changes in how crossovers are spread along chromosomes would move DNA between ends and middles without net growth. We did not test this: it needs recombination maps from many related species. It is our leading hypothesis and no more.

**Predictions.** (1) Species pairs whose crossover maps shifted toward the ends should show matching shifts in region length on all chromosomes. (2) In young moth fusions, the response to ancestral position should still be visible. (3) Within Lepidoptera, the part that depends on chromosome size should follow the known link between chromosome size and repeat density ([An & Nam 2025](https://doi.org/10.1093/gbe/evaf137)).

## What was known before

See `10_Literature_and_Novelty/PRIOR_ART_MATRIX.md`. Known: ends are repeat-rich; expansions are more frequent near ends; relative chromosome size is conserved; moving a region can change its size ([Ren et al. 2018](https://doi.org/10.3389/fgene.2018.00454)); stable size distributions can arise without regulation ([De et al. 2001](https://doi.org/10.1239/jap/996986747)). We found no earlier test of whether end-versus-middle shifts coincide across chromosomes, nor of current against ancestral position in region length. Our search was finite.

## Methods

- **Regions.** Stretches between conserved single-copy genes that are neighbours. Sources: published BUSCO positions for Lepidoptera, NCBI Gene positions otherwise.
- **Species pairs.** Closest relatives first, sharing no branch with an earlier pair. Trees: Lepidoptera, Wright et al. 2024; fishes, [Rabosky et al. 2018](https://doi.org/10.1038/s41586-018-0273-1); birds, [Claramunt et al. 2025](https://doi.org/10.1016/j.cub.2025.07.004); mammals, [Upham et al. 2019](https://doi.org/10.1371/journal.pbio.3000494). For groups without a tree file: at most one pair per node of the NCBI taxonomy.
- **Shift.** Within each chromosome and pair: log length ratio (clipped at its 5th and 95th percentiles) on centred log length and closeness to the end. At least 8 regions per chromosome.
- **Coordination.** Mean product of shifts of different chromosomes, divided by their mean square, with each pair scaled to equal weight.
- **Level and power.** In plant-sized samples cut from the animal data, false positives were 1 to 9% at the 5% level. Power was 98 to 100% for effects like those in Lepidoptera, fishes and mammal set 2, but 27 to 65% for those in birds and mammal set 1.
- **Fusions.** Merian elements give ancestral blocks. Both positions and length enter one regression with an intercept per block.

## Limitations

- The shared part is small, and most change is unexplained.
- The finding was made by exploration in seven datasets. Four of them had already been used to find the older, related "ends" contrast. The planned tests are what confirm it.
- Regions that can be followed are those not broken by rearrangement.
- The amphibian test rests on 7 species pairs. The insect test pools three orders; beetles alone are not significant. In plants, 44 of 74 planned pairs dropped out under the frozen quality rules, so the survivors are not a random sample.
- Assembly errors common to *both* members of a pair, or tied to ends but not to contig length, are not excluded.
- Plans were frozen and hashed on this machine, not in a public registry.

## References

- An, Nam (2025). Lepidopteran Genomes Have Denser Transposable Elements in Smaller Chromosomes, Likely Driven by Non-allelic Homologous Recombination. *Genome Biology and Evolution* 17 evaf137. [10.1093/gbe/evaf137](https://doi.org/10.1093/gbe/evaf137)
- Claramunt, Sheard, Brown et al. (2025). A new time tree of birds reveals the interplay between dispersal, geographic range size, and diversification. *Current Biology*. [10.1016/j.cub.2025.07.004](https://doi.org/10.1016/j.cub.2025.07.004)
- De, Ferguson, Sindi et al. (2001). The equilibrium distribution for a generalized Sankoff-Ferretti model accurately predicts chromosome size distributions in a wide variety of species. *Journal of Applied Probability* 38 324-334. [10.1239/jap/996986747](https://doi.org/10.1239/jap/996986747)
- Guarracino, Gyamfi, Human Pangenome Reference Consortium et al. (2026). Concerted evolution and unorthodox recombination of human subtelomeres. bioRxiv preprint. [10.64898/2026.07.10.737660](https://doi.org/10.64898/2026.07.10.737660)
- Hardison, Roskin, Yang et al. (2003). Covariation in Frequencies of Substitution, Deletion, Transposition, and Recombination During Eutherian Evolution. *Genome Research* 13 13-26. [10.1101/gr.844103](https://doi.org/10.1101/gr.844103)
- Nam, Ellegren (2012). Recombination Drives Vertebrate Genome Contraction. *PLoS Genetics* 8 e1002680. [10.1371/journal.pgen.1002680](https://doi.org/10.1371/journal.pgen.1002680)
- Rabosky, Chang, Title et al. (2018). An inverse latitudinal gradient in speciation rate for marine fishes. *Nature* 559 392-395. [10.1038/s41586-018-0273-1](https://doi.org/10.1038/s41586-018-0273-1)
- Ren, Huang, Cannon et al. (2018). A Mechanism for Genome Size Reduction Following Genomic Rearrangements. *Frontiers in Genetics* 9 454. [10.3389/fgene.2018.00454](https://doi.org/10.3389/fgene.2018.00454)
- Seixas, Edelman, Mallet (2021). Synteny-Based Genome Assembly for 16 Species of Heliconius Butterflies, and an Assessment of Structural Variation across the Genus. *Genome Biology and Evolution* 13 evab069. [10.1093/gbe/evab069](https://doi.org/10.1093/gbe/evab069)
- Upham, Esselstyn, Jetz (2019). Inferring the mammal tree: Species-level sets of phylogenies for questions in ecology, evolution, and conservation. *PLOS Biology* 17 e3000494. [10.1371/journal.pbio.3000494](https://doi.org/10.1371/journal.pbio.3000494)
- Wright, Stevens, Mackintosh et al. (2024). Comparative genomics reveals the dynamics of chromosome evolution in Lepidoptera. *Nature Ecology & Evolution* 8 777-790. [10.1038/s41559-024-02329-4](https://doi.org/10.1038/s41559-024-02329-4)
