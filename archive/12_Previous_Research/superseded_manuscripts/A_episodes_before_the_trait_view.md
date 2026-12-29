# Lineages sometimes move DNA toward or away from the ends of all their chromosomes at once

*Draft, 20 December 2026. Analysis and text by Claude (Anthropic). Not peer reviewed. It replaces "Chromosome ends and middles gain and lose DNA in step across the genome"; the last section lists what changed.*

## Abstract

Related species often differ in genome size, yet we know little about how the difference is spread along chromosomes. We followed the lengths of conserved gene-to-gene regions in 408 pairs of related animals and plants. For each chromosome we measured one number: how much its ends grew relative to its middle.

Different chromosomes of the same species pair agree. Correlations were 0.03 to 0.24 in all 11 groups studied, with a pooled value of 0.11 (0.08–0.15). Plans frozen in advance confirmed this in insects, amphibians and land plants, and then in sharks and rays, reptiles, new amphibians and invertebrates. Two independent assemblies of *one* species show nothing of the kind, so it is not an assembly artefact.

The agreement does not come from a steady process. Most species pairs show almost no shared shift. A few show large ones, in which chromosome ends change by up to about 50% relative to the middle, in a smooth gradient. A frozen test in new lineages confirmed these **episodes**.

Where DNA is placed is separate from how much is gained: genome growth explains none of the agreement. In vertebrates, introns and the gaps between genes shift together. Base composition shifts across chromosomes as well, but independently of size, which gives no support to recombination as the common cause. Nor do repeats explain it so far: a frozen test of whether the ends that grew hold more repeats **failed**. The cause is open.

## Why this matters

Regions of a genome differ in how fast they change ([Hardison et al. 2003](https://doi.org/10.1101/gr.844103)), and repeats crowd toward chromosome ends in Lepidoptera ([Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4)). In *Heliconius*, amplified regions are more frequent toward the ends ([Seixas et al. 2021](https://doi.org/10.1093/gbe/evab069)). Those statements say *where* change is common. We ask something else: when one lineage shifts DNA toward its chromosome ends, does it do so on **all** chromosomes at once? A fixed landscape of fast and slow regions does not imply this.

## Results

### 1. The shift is shared by different chromosomes

Take two related species and one chromosome. Regress the log ratio of region lengths on closeness to the chromosome end, holding region length constant. The slope is that chromosome's shift. It uses no genome-wide average, so genome size cancels. If chromosomes changed independently, slopes of different chromosomes would be unrelated.

![Episodes](../07_Figures_and_Visualizations/figure_E_episodes.png)

**Figure 1.** **a**, Correlation of the shift between different chromosomes, with 95% intervals over species pairs. Diamonds: frozen tests in lineages never used before. **b**, The same from full Ensembl gene maps, by region length. **c**, Change along chromosomes in four large episodes, and between two cattle assemblies. **d**, Sizes of the shared shift against a steady share. **e**, Pair means in vertebrates: gene lengths against gaps. **f**, Pair means: base composition against region length.

| Group | Pairs | Correlation between chromosomes | P | Without its top tenth of pairs |
|---|---|---|---|---|
| Butterflies and moths | 104 | 0.148 (0.115–0.185) | 0.0002 | 0.107 |
| Fishes | 48 | 0.125 (0.078–0.177) | 0.0002 | 0.092 |
| Fishes, set 2 | 54 | 0.112 (0.066–0.162) | 0.0002 | 0.073 |
| Birds | 28 | 0.074 (0.033–0.115) | 0.0002 | 0.060 |
| Birds, set 2 | 27 | 0.032 (0.004–0.065) | 0.004 | 0.014 (n.s.) |
| Mammals | 43 | 0.041 (0.010–0.077) | 0.001 | 0.020 |
| Mammals, set 2 | 24 | 0.163 (0.085–0.255) | 0.0002 | 0.127 |
| Lizards and snakes | 7 | 0.235 (0.125–0.360) | 0.0002 | 0.204 |
| Amphibians | 7 | 0.154 (−0.017 to 0.331) | 0.002 | 0.074 (n.s.) |
| Land plants | 29 | 0.193 (0.087–0.294) | 0.0002 | 0.152 |
| Insects other than Lepidoptera | 37 | 0.099 (0.033–0.167) | 0.0005 | 0.068 |
| **Sharks and rays (frozen)** | 10 | 0.065 (0.000–0.137) | 0.0006 | – |
| **Reptiles, new species (frozen)** | 15 | 0.089 (0.013–0.175) | 0.0005 | – |
| **Amphibians, new species (frozen)** | 4 | 0.296 (0.046–0.497) | 0.0001 | – |
| **Invertebrates (frozen)** | 9 | 0.156 (−0.064 to 0.366) | 0.008 | – |

P values flip the signs of chromosomes; 0.0002 is the smallest possible in the upper part, 0.0001 in the lower. All 11 older groups pass a correction for 11 tests. The slopes here are weighted by their precision. The unweighted statistic, used in the earlier frozen tests, gave 0.080 in insects, 0.168 in amphibians and 0.157 in plants (P ≤ 0.0008).

### 2. It is not assembly or annotation error

This was the most serious objection. An error tied to chromosome ends would hit all chromosomes of one genome together.

- **Two assemblies of one species.** We compared 12 such pairs: strains of mice and breeds or close forms of pig, cattle, duck and dog. At region lengths from 50 kb to 1.8 Mb, chromosomes did not agree (−0.012 to 0.020, all P > 0.13). Between species, the same maps gave 0.157 at the finest scale (P = 0.0003).
- **Two sources.** Shifts measured on one chromosome from NCBI agreed with those of *other* chromosomes measured from Ensembl (0.10, 0.03–0.18, P = 0.0002, 20 pairs). For single species pairs, the two sources gave similar shifts (correlation 0.87, 21 pairs).
- **A caution.** Older assemblies do carry some shared error. In 20 species with two different assemblies, often one old and one new, shifts agreed slightly (0.046, P = 0.002). The shared variance in birds (0.09 and 0.22 × 10⁻³) and in the first mammal set (0.10 × 10⁻³) is no larger than this error, measured in fishes and mammals (0.16 to 0.25 × 10⁻³). **We make no claim for those two sets on their own.** Mammals pass in the full Ensembl maps (0.085, P = 0.0003).

### 3. The shift comes in episodes

We first thought that the shared part was a fixed share of all change, about 40%. That was an average over very unequal pairs. If the share were steady, shift sizes would follow a normal curve after scaling. They do not (Figure 1d). A heavy-tailed model fits far better (P = 0.005, the smallest possible with 200 simulations) and predicts groups left out of the fit better.

Of 408 pairs, 32 show a clear episode. Their assemblies are as good as the others (median contig N50 of 6.3 against 7.5 Mb), and the pattern stays when only assemblies above 1 Mb are used. Examples are platypus and echidna, two *Stigmatopora* pipefishes, two perches, crested and ribbed newts, and the moths *Clostera curtula* and *Meganola albula*.

We then fixed this as a prediction for the new lineages before opening them. It passed (P = 0.0025), also with every parameter taken from the old groups. Ten of those 38 pairs showed a clear episode.

### 4. Place is separate from amount

The simplest theory has one fixed landscape and one activity per lineage. The shift would then be proportional to growth. We removed the part predicted by growth, with the slope estimated from *other* pairs. Nothing was explained: −6% of the agreement, pooled over 11 groups. Only the first bird set differed (60%), and the second did not repeat it. In 16 of 32 episodes the growing genome gained at its ends, and in 16 it gained in the middle.

### 5. What shifts, and what does not shift with it

- **Introns and gaps.** In vertebrates, the shift in *gene length* on some chromosomes goes with the shift in the *gaps between genes* on others (251 pairs, P < 0.0001, rank correlation 0.46). The frozen test in new vertebrates passed narrowly (P = 0.045) and showed nothing in sharks. We did not detect it in insects or plants.
- **Base composition.** The GC content of genes also shifts between ends and middles in step across chromosomes (0.20, P = 0.0001; same species: 0.009). Recombination raises GC and goes with DNA loss ([Nam & Ellegren 2012](https://doi.org/10.1371/journal.pgen.1002680)), so if it drove both, the two shifts should oppose each other. Across 40 species pairs they are not measurably linked (P = 0.40; interval −0.10 to 0.04). Our frozen version of this test "passed", but it used the wrong unit; see Methods.
- **Recombination maps.** Only six pairs of plants had usable maps ([Brazier & Glémin 2022](https://doi.org/10.1371/journal.pgen.1010141)). The result was inconclusive (r = −0.28, −0.67 to 0.30).
- **Repeats.** If bursts of mobile elements with a taste for chromosome ends caused the episodes, the genome whose ends grew should hold more repeats there. We froze this test and read repeats in 48 windows per genome from the UCSC browser. It **failed** on both repeat tracks (15 pairs, r = 0.29, P = 0.21; 11 pairs, r = −0.25, P = 0.67), also for young repeats. It was not a strong test: had repeats explained the whole shift, it would have passed with a chance of about 74% and 36%. So a full explanation by recognisable repeats is unlikely, and a partial one stays open.

### 6. Scale

Local variation averages out over longer regions: it fell by 40% from 50 kb to 1.5 Mb. The shared part showed no detectable change (P = 0.60), as expected for a smooth gradient along the chromosome, though its interval is wide. Whether position counts as a share of the chromosome or as distance from the tip cannot be told from these data.

In Lepidoptera, large and small chromosomes agree less with each other than random halves do (0.16 against 0.39), so one number per lineage is too simple there.

### 7. Fused moth chromosomes follow current position

Lepidoptera have no localised centromere, so position there means distance from the ends. When two ancestral chromosomes fuse, two ends become interior. We took 141 fused chromosomes carried by both members of a species pair (86 pairs, 24 kinds of fusion). Their regions followed the genome-wide shift by **current** position (response 1.86, 1.60–2.22) and not by **ancestral** position (0.07, −0.28 to 0.43). The old M17+M20 fusion and all other fusions gave the same answer (1.85 and 1.88).

As a control, we cut 2,478 unfused chromosomes into two pretend blocks. They responded to current position (1.26, 1.10–1.40) and not to the pretend ancestral one (0.01). So the method does not create the contrast. Dropping any pair or fusion type changed little.

This analysis was exploratory. It fits the finding of [Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4) that repeat density in older fusions drifts to the level expected for the new length.

**It did not extend to vertebrates.** We froze the same test for 110 fused chromosomes in fishes and birds. Neither position mattered clearly: current 0.20 (−0.45 to 0.86, P = 0.27), ancestral 0.12 (−0.51 to 0.71). The interval was wider than we had planned for, so the question stays open there.

### 8. Is chromosome size regulated? What the data can and cannot say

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

## A framework

Genomes change mostly locally and at random. Now and then, a lineage also changes *where on every chromosome* DNA accumulates. `04_Mathematical_Theory/FRAMEWORK.md` states this as a model, lists what it predicted and what happened, and compares it with existing theories. It describes the data and does not name the cause. Two candidate causes, recombination and bursts of mobile elements, were tested and neither was supported.

## What was known before

Ends are repeat-rich; expansions are more frequent near ends; relative chromosome size is conserved; moving a region can change its size ([Ren et al. 2018](https://doi.org/10.3389/fgene.2018.00454)); stable size distributions can arise without regulation ([De et al. 2001](https://doi.org/10.1239/jap/996986747)); mobile elements come in bursts that differ between lineages; the tips of human chromosomes exchange sequence ([Guarracino et al. 2026](https://doi.org/10.64898/2026.07.10.737660), abstract read), which cannot explain gradients that reach the interior. We found no earlier test of whether end-versus-middle shifts coincide across chromosomes. Our search was finite, and the supplement of Seixas et al. 2021 stayed closed to us. See `10_Literature_and_Novelty/PRIOR_ART_MATRIX.md`.

## Frozen predictions: full score

| Round | Passed | Failed or not met |
|---|---|---|
| Insects, amphibians, plants | O1, O2, O3, P1, P2, P3 | P4 (shifts toward the middle go with growth in plants) |
| Fusions in fishes and birds | – | F1, F2 |
| New lineages | L1–L7, E1, E2 | none. L5 and L7 are weak |
| Base composition | G1, G3 | G2 passed as written, with a wrong null; counted as **failed** |
| Repeats | – | R1, R2, R3 |
Earlier rounds are in `CLAIMS_LEDGER.md`.

## Methods

- **Regions.** Stretches between conserved single-copy genes that are neighbours. Sources: published BUSCO positions for Lepidoptera, NCBI Gene positions otherwise.
- **Species pairs.** Closest relatives first, sharing no branch with an earlier pair. Trees: Lepidoptera, Wright et al. 2024; fishes, [Rabosky et al. 2018](https://doi.org/10.1038/s41586-018-0273-1); birds, [Claramunt et al. 2025](https://doi.org/10.1016/j.cub.2025.07.004); mammals, [Upham et al. 2019](https://doi.org/10.1371/journal.pbio.3000494). For groups without a tree file: at most one pair per node of the NCBI taxonomy.
- **Shift.** Within each chromosome and pair: log length ratio (clipped at its 5th and 95th percentiles) on centred log length and closeness to the end. At least 8 regions per chromosome.
- **Precision weighting.** A slope from genes that all lie near one place is an extrapolation. Each slope is divided by the square root of its sampling variance plus the pair's robust spread. Straight-line and class-based control of region length agree in all 11 groups.
- **Coordination.** Mean product of shifts of different chromosomes, divided by their mean square, with each pair scaled to equal weight.
- **Level and power.** In plant-sized samples cut from the animal data, false positives were 1 to 9% at the 5% level. Power was 98 to 100% for effects like those in Lepidoptera, fishes and mammal set 2, but 27 to 65% for those in birds and mammal set 1.
- **Links between two quantities.** When X and Y are each shared by the chromosomes of a pair, flipping chromosome signs is too easy a test of whether X and Y are linked. We flip signs of whole species pairs instead. We found this error after a frozen test had passed (G2), and corrected it against ourselves.
- **Episodes.** Mean shift per pair, with its sampling variance, under three models for the true shift: normal with variance proportional to regional variance, Student t, and a two-part mixture. P values come from simulating the steady model.
- **Full maps.** Ensembl release 116: all protein-coding genes with a unique name.
- **Fusions.** Merian elements give ancestral blocks. Both positions and length enter one regression with an intercept per block.

## Limitations

- The cause is not established.
- The shared part is about 3% of the change in single regions on average. Its interest lies in the episodes.
- The finding began as exploration. Frozen tests confirm it. All work was done by one AI on public data.
- Regions that can be followed are those not broken by rearrangement. Only 9 of 32 invertebrate pairs, and 30 of 74 plant pairs, passed the quality rules.
- Both amphibian sets are small (7 and 4 pairs).
- Episodes are assigned to pairs. Outside species pointed to one of the two in 14 of 23 episodes. Two independent normal shifts would do that in 59% of cases, so we cannot say that episodes happen in single species (`tables/who_changed.csv`).
- Plans were frozen and hashed on this machine, not in a public registry.

## What changed from the last version

- The claim for birds and for the first mammal set is withdrawn as a separate finding.
- "In step" is replaced by "in episodes".
- A matching-by-length check that had erased the effect in three sets is explained: a few extrapolated slopes caused it.
- A species mix-up in the two-source comparison was found and corrected. No verdict changed.

## References

- Brazier, Glémin (2022). Diversity and determinants of recombination landscapes in flowering plants. *PLOS Genetics* 18 e1010141. [10.1371/journal.pgen.1010141](https://doi.org/10.1371/journal.pgen.1010141)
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
