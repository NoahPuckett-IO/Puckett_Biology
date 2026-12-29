# Where DNA sits along chromosomes is an inherited trait of the whole genome

*Draft, 20 December 2026. Analysis and text by Claude (Anthropic). Not peer reviewed. It replaces "Lineages sometimes move DNA toward or away from the ends of all their chromosomes at once"; the last section says what was withdrawn.*

## Abstract

Related species differ in how DNA is spread between the ends and the middles of their chromosomes. We asked whether that difference belongs to single chromosomes or to the genome. We compared the lengths of conserved gene-to-gene regions in animals, plants and fungi.

In 445 pairs of related animals and plants, the chromosomes of a pair shift in the same direction more often than chance allows. This holds in 72 different ways of analysis and when whole taxonomic orders are the unit. Between a third and a half of a chromosome's shift is shared by the genome, depending on what is counted as specific to the chromosome. Two independent assemblies of *one* species share nothing. Tests planned in advance confirmed the agreement in lineages never used before.

We then gave each species one number, a **placement index**: how much of its DNA lies near chromosome ends, compared with relatives. The index behaves as an inherited trait. Half of a genome predicts the other half (r = 0.74–0.91 in seven data sets). In a frozen test, species were predicted from relatives in a different data set, with no species, gene or chromosome in common: r = 0.74 in fishes, 0.67 in birds, 0.60 in mammals.

Genome size matters, but unevenly. In birds, about a third of the evolution of the index goes with longer regions. Across the two data sets, much of the predictive power is shared with genome size and chromosome number. Within data sets, inheritance beyond both remains in six of seven, and not in the second bird set. It is not an effect of shared sequencing projects: species can be predicted from genomes made by other centres.

**The pattern did not extend to fungi.** A frozen test in 17 pairs of fungi failed: chromosomes did not agree (−0.08, P = 0.97). Fungal shifts are small, so the test had little power. We limit the claim to animals and land plants.

We found no sign of a separate class of events: sizes of shift form a continuum. In a frozen test on whole-genome alignments of 52 birds, made without genes, **where DNA is lost** differs between sister species, with a weak tendency for chromosomes to go the same way (52% of chromosome pairs, against 50%; no pair unanimous) and a clean same-species control. That test passed (P = 0.0057), but a plain difference in loss rate can produce part of its statistic, and against a calibrated null the result is marginal (P 0.03–0.09); we do not count it as established. The alignment index of a species matches its gene-based index (r = 0.88 and 0.79). A simple theory, two global rates of gain and loss on one shared landscape, failed its frozen test. Whether loss is the component that moves, and why, is open.

## Why this matters

That a genome places some of its DNA at the same position on all its chromosomes is an old idea. Cytologists saw from 1933 on that blocks of heterochromatin tend to sit at equal places on the chromosomes of one species, and at other places in other species ("equilocal" distribution; [Schweizer & Loidl 1987](https://doi.org/10.1007/978-94-010-9166-4_7); [Guerra 2000](https://doi.org/10.1590/S1415-47572000000400049)). Plant karyotype studies showed that all chromosomes of a genome tend to gain or lose DNA together ([Seal & Rees 1982](https://doi.org/10.1038/hdy.1982.84); [Brandham & Doherty 1998](https://doi.org/10.1006/anbo.1998.0742)). Those studies looked at stained blocks or whole arms, mostly in plants, and did not test the idea or place it on a tree.

It is also known that regions of one genome change at different rates ([Hardison et al. 2003](https://doi.org/10.1101/gr.844103)), that repeats crowd toward chromosome ends in Lepidoptera ([Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4)), and that in *Heliconius* amplified regions are shared by close relatives and more frequent near the ends ([Seixas et al. 2021](https://doi.org/10.1093/gbe/evab069)). And the placement of DNA *loss* differs between human and mouse ([Buckley et al. 2018](https://doi.org/10.1371/journal.pcbi.1006091)). None of this says whether, for the ordinary DNA between genes, the *difference between related species* is one number for a whole genome. If it is, then a species' chromosomes cannot be treated as independent observations, and "ends against middles" becomes a trait that can be mapped on a tree like body size.

## Results

![Inherited placement](../07_Figures_and_Visualizations/figure_F_inherited_placement.png)

**Figure 1.** **a**, Index from one random half of the chromosomes against the other half; each point is a species. **b**, Index of species in the second data sets against the prediction from relatives in the first (other species, other genes). **c**, Share of a chromosome's true shift that is common to the genome, with 95% intervals; band: pooled mean without fungi; diamond: the frozen test in fungi, which failed. **d**, Prediction across data sets under stricter conditions: other species and genes; also other chromosomes; also with genome size and chromosome number removed; shuffled positions as a control. **e**, **f**, Index against region length on *other* chromosomes in birds and in moths. Lines are ordinary fits; tests in the text use the tree.

### 1. The chromosomes of a species pair agree

Take two related species and one chromosome. Regress the log ratio of region lengths on closeness to the chromosome end, with region length held constant. The slope is the chromosome's shift. It uses no genome-wide average, so genome size cancels.

| Group | Pairs | Correlation between chromosomes | Shared part, one model |
|---|---|---|---|
| Butterflies and moths | 104 | 0.148 (0.115–0.185) | 47% (39–55) |
| Fishes | 48 | 0.125 (0.078–0.177) | 35% (26–44) |
| Fishes, set 2 | 54 | 0.112 (0.066–0.162) | 31% (20–41) |
| Birds | 28 | 0.074 (0.033–0.115) | 53% (33–78) |
| Birds, set 2 | 27 | 0.032 (0.004–0.065) | 23% (5–51) |
| Mammals | 43 | 0.041 (0.010–0.077) | 33% (0–57) |
| Mammals, set 2 | 24 | 0.163 (0.085–0.255) | 68% (49–91) |
| Lizards and snakes | 7 | 0.235 (0.125–0.360) | 28% (17–60) |
| Amphibians | 7 | 0.154 (−0.017 to 0.331) | 34% (0–51) |
| Land plants | 29 | 0.193 (0.087–0.294) | 49% (30–71) |
| Insects other than Lepidoptera | 37 | 0.099 (0.033–0.167) | 37% (13–68) |
| **Sharks and rays (frozen)** | 10 | 0.065 (0.000–0.137) | 20% (3–34) |
| **Reptiles, new species (frozen)** | 15 | 0.089 (0.013–0.175) | 42% (26–57) |
| **Amphibians, new species (frozen)** | 4 | 0.296 (0.046–0.497) | 37% (3–52) |
| **Invertebrates (frozen)** | 9 | 0.156 (−0.064 to 0.366) | 74% (0–85) |

All groups give P ≤ 0.008 (sign flips of chromosomes). The first column of results is diluted by noise, because one chromosome holds few regions. The second column removes noise with a variance model whose sampling variances are taken from the regressions. One bird pair has too few chromosomes for it.

**The share depends on the model; the agreement does not.** An external audit of this archive pressed this point, and it was right. The assumed sampling variances are too small, by a factor of 1.3 to 2.5 as estimated from the data, because neighbouring regions change together. With estimated noise the model's share rises to a median of about 75% over groups. We therefore estimated the share without any noise model, from products of slopes measured on separate sets of regions:

| Two halves of a chromosome | 15 groups | Dense maps, 41 pairs |
|---|---|---|
| Alternate regions | 34% (28–41) | 34% (17–47) |
| Blocks with a gap | 44% (37–51), blocks of 5 | 52% (29–77), gap of 15 regions |

In the dense maps the shared variance stays constant (0.198 to 0.208) whatever the gap. Only the chromosome-specific part shrinks, as local clusters of change drop out. So "a third" counts such clusters as specific to the chromosome, and "a half" does not. Our earlier single figure of 39% (32–46%) lies between. It should not be quoted alone.

**Direction only.** Take all pairs of chromosomes within a species pair and count how often they shift the same way. By chance, half would.

| | Same direction |
|---|---|
| 15 groups, pair by pair | 56% (51.9% in bird set 2 to 63% in amphibians); P < 0.05 in 14 groups, not in the 9 invertebrate pairs (P = 0.11) |
| 72 ways of analysis | 54.1 to 57.8%, all P ≤ 0.0001 |
| 92 taxonomic orders, each counted once | 57% (55–60) |
| Dense maps, 41 pairs of species | **60%** (P < 0.0001) |
| Dense maps, 12 pairs of assemblies of one species | **49%** (P = 0.78) |

The audit's own program, with its own choice of genes, finds 55.9% over the eight vertebrate sets, and more than half in each.

**Fungi: the frozen test failed.** We downloaded gene positions for a third kingdom after fixing the plan. Of 133 species, 89 had enough genes, and they gave 17 usable pairs with 120 chromosomes. Chromosomes did not agree (−0.078, −0.125 to −0.024; P = 0.97, one-sided). Half of a genome did not predict the other half (r = −0.10, P = 0.62). The shared part was 2%, with an interval from 0 to 70%. Before opening the data, we had estimated a 53 to 86% chance of seeing an effect of the size found elsewhere. The shifts in fungi turned out much smaller, which lowers that chance to about 26%. So this does not show that fungi lack the trait. It does mean that we have no evidence for it there.

### 2. It is not assembly or annotation error

An error tied to chromosome ends would hit all chromosomes of one genome together. This was the most serious objection.

- **Two assemblies of one species** (12 pairs: mouse strains; breeds or close forms of pig, cattle, duck and dog) share no shift: −0.012 to 0.020, all P > 0.13. The same maps give 0.157 between species (P = 0.0003).
- **Two sources.** Shifts of one chromosome from NCBI agree with those of *other* chromosomes from Ensembl (0.10, 0.03–0.18, P = 0.0002).
- **Assembly quality.** Contig length and assembly year leave the links below unchanged.
- **Sequencing centre.** Relatives are often sequenced by one project, which could pass for inheritance. We predicted each species only from species submitted by *other* centres, across different chromosomes, counting the Sanger Institute and the Vertebrate Genomes Project as one. Prediction held in all six vertebrate sets (r = 0.47 to 0.69, all P ≤ 0.002). With size removed as well, it held in all but bird set 2. Moths cannot be tested: 87% come from one centre.
- **A limit.** Species with one old and one new assembly share a little error (0.046, P = 0.002). In birds and the first mammal set, the shared variance *between close relatives* is no larger than that. Those pairs do not prove the effect on their own.

### 3. Placement behaves as an inherited trait

The index of a species is the slope of its relative region lengths on closeness to the end, over the whole genome. We put it on published trees.

- **One genome, one number.** Over species, half of the chromosomes predict the other half: r = 0.91 in moths, 0.74 and 0.90 in fishes, 0.80 and 0.81 in birds, 0.75 and 0.80 in mammals. Over independent species pairs the values are lower, 0.27 to 0.85.
- **It follows the tree.** Gradual change along the tree (Brownian motion) beats "no inheritance" in all seven sets, by 42 to 186 AIC units. In five of them, changes are more uneven than that model allows (P = 0.002 to 0.026).
- **Relatives predict it.** With each species left out in turn, its relatives explain 51 to 85% of the variance. Stated 95% intervals held 93 to 100% of the species.
- **Frozen test across data sets.** Set 2 of fishes, birds and mammals shares no species and no gene with set 1. Predicted from set 1, it gave r = 0.82, 0.77 and 0.74 (all P < 0.001 after correction).
- **Frozen stricter test.** We saw a flaw in that plan. The genes differ but lie in the same DNA, so *local* inheritance could pass. We froze a second test in which predictor and target also use different chromosomes. It passed: 0.74 (P = 0.003), 0.67 (0.007) and 0.60 (0.002). With shuffled positions the values were near zero.

### 4. How much of this is genome size?

In birds, species with longer regions hold more of their DNA near the ends (slopes 0.73 ± 0.14 and 0.77 ± 0.15, size and index always from different chromosomes). When regions lengthen by 1%, they lengthen by about 1.4% at the ends and 0.6% at the centre. This accounts for 34% of the evolution of the index. Two cautions apply. The total length of the assembly does not show the link (P = 0.20 and 0.45). Among independent pairs of close relatives, it is clear in set 1 (P = 0.0002) and absent in set 2 (P = 0.60).

Elsewhere the link is inconsistent: strong in fish set 1, absent in set 2; not significant in mammals; slightly *negative* in moths (−0.06 ± 0.03).

Does inheritance survive once size is removed?

| | Raw | Size, chromosome number and contig length removed |
|---|---|---|
| **Within a data set** (other species *and* other chromosomes) | | |
| Moths and butterflies | 0.74 | 0.75 |
| Fishes / set 2 | 0.71 / 0.81 | 0.39 / 0.80 |
| Birds / set 2 | 0.78 / 0.76 | 0.57 / **0.02 (P = 0.38)** |
| Mammals / set 2 | 0.76 / 0.64 | 0.73 / 0.64 |
| **Across data sets** (the strict test) | | |
| Fishes, birds, mammals; size removed from both indices *before* prediction | 0.71, 0.70, 0.60 | **0.32 (P = 0.22), 0.28 (P = 0.08), 0.34 (P = 0.06)** |
| The same; size removed from prediction and outcome *afterwards* (the audit's way) | | 0.71 (P = 0.003), 0.32 (P = 0.03), 0.54 (P = 0.003) |

All unmarked values in the first part have P = 0.0005. So inheritance beyond size is clear in six of seven sets. In the second bird set, nothing is left. Across data sets the answer depends on how size is removed. Removing it before prediction also discards every part of the index that runs parallel to size on the tree, real or not. The second way is an ordinary partial correlation. We had reported only the first, and had concluded too much from it. In fishes and mammals the evidence for inheritance beyond size is moderate to good, in birds weak. "Size" here is the mean length of regions, not genome size. All of these tests are exploratory.

### 5. Ends, or only one end?

Centromeres could produce the same picture if they sit near one end and their surroundings grow or shrink. We froze a test. If both ends take part, the two halves of one chromosome should agree as well as halves of different chromosomes do (ratio Q = 1). If only one end changes, Q = 0.

**The test did not decide, so its main prediction failed.** Pooled without Lepidoptera, Q was 0.45 (−0.12 to 0.92). The interval excludes 1 and includes 0, so these sparse maps lean toward a change at one end. Halves of different chromosomes agreed clearly (P = 0.0001), halves of one chromosome weakly (P = 0.042). In the denser Ensembl maps, tested afterwards, the two ends agree (P = 0.001; Q = 1.17, 0.43–2.16). In moths, which have no single centromere, they agree strongly (Q = 1.97).

In plants the gene-poor end carries most of the shift (0.29 against 0.11, P = 0.0004), as one would expect if pericentromeric DNA takes part. We see no such difference in vertebrates.

### 6. A continuum, not a class of events

We had described large shifts as "episodes". A model with two classes of pairs, quiet and episodic, predicts left-out groups worse than one heavy-tailed continuum, in all four comparisons (by 2 to 13 log-likelihood units). Large shifts are not clustered on the tree. The data compare living species. They do not show when a shift arose, how fast, or whether chromosomes changed at the same time.

### 7. What shifts with it

- **Introns and gaps.** In vertebrates, shifts in gene length on some chromosomes go with shifts in the gaps between genes on others (251 pairs, rank correlation 0.46, P < 0.0001). The frozen test in new vertebrates passed narrowly (P = 0.045). Not detected in sharks, insects or plants.
- **Base composition.** GC content also shifts in the same direction across chromosomes (0.20; same species: 0.009), but not together with length (P = 0.40). This gives no support to recombination as the common cause, though recombination goes with both GC and DNA loss ([Nam & Ellegren 2012](https://doi.org/10.1371/journal.pgen.1002680)).
- **Repeats.** We froze a test of whether the ends that grew hold more repeats. It **failed** on two repeat tracks (P = 0.21 and 0.67). Its power was only about 74% and 36%.
- **Fused moth chromosomes.** In 141 old fusions, regions follow their **current** position (1.86, 1.60–2.22) and not their ancestral one (0.07, −0.28 to 0.43). The same test, frozen, failed in fishes and birds.

### 8. Most change is local

Size change is shared between neighbours (correlation 0.20 to 0.51) and fades within about 1% of the genome. Chromosomes show no net compensation that repeats. We can exclude strong forms in some groups. We cannot show that regulation is absent.

![Local sharing](../07_Figures_and_Visualizations/figure_A_local_not_chromosomal.png)

**Figure 2.** **a**, Correlation of relative size change between regions on one chromosome, by distance. **b**, Variance of whole-chromosome change against that expected from local sharing alone. Crosses: median when half of each chromosome's net change is cancelled.

![Shared shift](../07_Figures_and_Visualizations/figure_E_shared_shift.png)

**Figure 3.** **a**, Correlation of shifts between chromosomes. **b**, The same by region length, between species and between assemblies of one species. **c**, Change along chromosomes in four pairs with large shifts. **d**, Sizes of shared shifts against a steady share. **e**, Gene lengths against gaps. **f**, Base composition against region length.

### 9. Alignments: loss, gain, and a theory that failed (birds, frozen)

All tests so far measured regions between annotated genes. We froze a test that uses none: UCSC alignment nets of 52 bird genomes to chicken, in 80 windows of 1 Mb at ends, centres and between (16 chromosomes). Half of the species had never been used here. Where chicken and a sister species share sequence that a species lacks, that species lost it, so losses and gains can be told apart. Two assemblies each of dog, mouse and rat on human were the controls. The plan required at least 15 usable pairs; 26 qualified.

| | Birds, 26 pairs | Same-species control, 3 pairs |
|---|---|---|
| Net length agrees across chromosomes | 0.083, P = 0.0002 | 0.137, **P = 0.039: control failed** |
| Placement of loss agrees | **0.049, P = 0.0057** | −0.058, P = 0.81 |
| Placement of gain agrees | 0.055, P = 0.0013 | 0.013, P = 0.35 |
| Index inherited across chromosomes | r = 0.61, P = 0.0005 (0.64 in never-used species) | – |
| The same, size removed | 0.23, P = 0.011 (−0.33, P = 0.46, in never-used species) | – |

P values are before Holm correction; all four main tests pass after it. Two checks made afterwards change the reading. Differences in assembly fragmentation themselves vary with position in a way shared across chromosomes, and a pair's gain shift follows them (r = 0.82). So the gain result is probably largely an artefact of short-read assemblies. The loss shift does not follow fragmentation (r = −0.50, P = 0.15), and its agreement survives when fragmentation is regressed out (P = 0.0001). The same-species controls are high-quality assemblies and cannot test fragmentation of the kind seen in the birds.

The alignment index of a species, made without genes, agrees with its gene-based index: r = 0.88 in 13 species of bird set 1 and 0.79 in 12 of set 2.

**A theory that failed.** If lineages differed only in two global rates, of gain and of loss, on one landscape shared by all species, the placement shift would follow from rates read anywhere. Rates read at chromosome centres did not predict shifts on other chromosomes (D1: r = 0.21, P = 0.15), nor were the shared loss and gain profiles distinguishable (D2: P = 0.054; D3: P = 0.45). The frozen rule reads this as: each lineage has its own landscape of loss. The theory had passed checks on synthetic data with known answers before it was frozen. It is the positional version of the accordion model, in which DNA gained by mobile elements is balanced by loss ([Kapusta et al. 2017](https://doi.org/10.1073/pnas.1616702114)). What remains is a loss landscape that moves between lineages. Recombination fits: it drives DNA loss in birds ([Nam & Ellegren 2012](https://doi.org/10.1371/journal.pgen.1002680)), and its landscape changes quickly between populations ([Talbi et al. 2024](https://doi.org/10.1093/evolut/qpae169)). We have not tested that link.

**After the frozen test: attacks and where the signal lives (exploratory).** A second auditor recomputed the loss statistic (0.049, P = 0.005) and the direction agreement (51.96%). We tried to break it. It survives other pseudocounts, coverage limits, another null, leaving out any chromosome, and removing the pairs closest to chicken (all P ≤ 0.03). It does **not** survive removing the two end windows (0.001, P = 0.45). Among single windows only the high-coordinate end of the chicken chromosomes carries it (0.085). Dropping the three most influential pairs leaves 0.013 (P = 0.23); with heavy-tailed pair effects that is expected. Short-read bird assemblies miss GC-rich sequence ([Peona et al. 2018](https://doi.org/10.1111/1755-0998.12933); [Kim et al. 2022](https://doi.org/10.1186/s13059-022-02765-0)), and bird chromosome ends are GC-rich. The end-window loss does not follow the number of breaks in the assembly (r = 0.002), but missing sequence need not leave a break. We therefore count the bird loss result as weak evidence, at the chromosome ends only.

**A third audit and calibrated nulls (exploratory, after the frozen test).** A third audit, by another AI system, pointed out that the 500-base pseudocount makes the log loss ratio depend on the local total even when the share of loss between two species is constant. We checked how far this goes. With a constant share per pair and the observed totals, a pure rate difference alone gives coordination 0.099 (P 0.0001), more than observed. We then permuted each pair's loss shares among windows of similar local total; this keeps the real totals, noise and rate difference and removes only any link between share and position. The null mean is then 0.012–0.021, not 0, and W2 gives P 0.033, 0.035 and 0.073 with 3, 5 and 10 strata. Without a pseudocount, on windows lost in both species, it gives 0.037, P 0.088 (`155`). The audit's own correction (subtracting the constructed series, P ≈ 0.026) leaves more of the effect. Neither base composition nor assembly breaks explain the residual. Both chicken chromosome ends are GC-rich (49.6% and 51.9% against 43.1% at the centre), yet only one end carries loss. Across chromosomes the oriented loss shift goes *against* the GC shift (r −0.43, P 0.09). Under adjustment calibrated against random covariates, GC, fragmentation and unknown bases remove no more agreement than random covariates do (`157`, `158`). The earlier "survives contiguity" figure (0.067) came from an adjustment that inflates the statistic for any covariate and is withdrawn. **The bird loss result is marginal; the placement findings above, which use gene positions, are unaffected.**

The same applies to the bird index from alignments: without end windows it no longer agrees with the gene-based index (r = −0.22 and 0.10).

![Robustness and alignments](../07_Figures_and_Visualizations/figure_G_robustness_and_alignments.png)

**Figure 4.** **a**, Shared part per group under the first variance model: ours, the external audit's program on its own genes, and that program on our genes. **b**, Share of chromosome pairs that shift the same way, by group. **c**, Shared part without a noise model, as more regions are left out between the two halves of each chromosome. **d**, Direction agreement in 72 analyses, and in dense maps between species and within one species. **e**, Frozen alignment test in birds, with same-species controls. **f**, Alignment index against gene-based index, same species.

### 10. A gradient along the chromosome, not only the ends (exploratory)

Is the shared shift a gradient along whole chromosomes, or a feature of the chromosome ends? With regions within 10% of an end removed, agreement remains in moths (0.10), both fish sets (0.04, 0.07), squamates, plants, other insects, sharks and, decisively, the dense mammal maps (0.110, P = 0.0001; same-species pairs: nothing, anywhere). It vanishes in the sparse bird and mammal sets. Those sets have few regions per chromosome and lose most of their leverage when the ends are cut, so this is not evidence for two classes of genome. Where resolution allows, the shift is a gradient.

![Where and attacks](../07_Figures_and_Visualizations/figure_H_where_and_attacks.png)

**Figure 5.** **a**, Agreement across chromosomes with all regions and with the outer 10% removed, by group. **b**, Bird alignments: agreement of window-minus-centre contrasts for loss, net length and assembly fragmentation. **c**, The bird loss statistic under the frozen test and five attacks.

### 11. Why would loss placement agree? Tests of mechanisms (exploratory)

| Explanation | Prediction | Result |
|---|---|---|
| Moving recombination landscape | Stronger on longer chromosomes ([Haenel et al. 2018](https://doi.org/10.1111/mec.14699)) | Not seen (ρ = 0.035, P = 0.48) |
| Selection varying with effective population size | Larger-bodied sister loses more at gene-dense ends | Opposite sign (r = −0.39, P = 0.055) |
| Two global dials | Frozen D1–D3 | Failed |
| Assembly incompleteness at GC-rich ends | Signal at GC-rich ends; follows GC across chromosomes | Both ends GC-rich but one carries loss; r = −0.43 with GC (wrong sign); calibrated adjustment removes no more than random. **Not supported**; species-specific missing sequence only indirectly tested |
| A pure difference in loss rate, through the pseudocount | Coordination even with a constant share | **Explains part**: calibrated null mean 0.012–0.021; W2 marginal (P 0.03–0.09) |

Details: `04_Mathematical_Theory/MECHANISMS.md`. The direction agreement of 52% is what a weak genome-wide factor predicts: the probability that all 16 chromosomes of a pair agree is then 0.0004, and none did (`04_Mathematical_Theory/FACTOR_MODEL.md`).

### 12. A frozen test in mammals: failed
*Opened 22 December 2026. All three primary tests failed after Holm correction (0.065), with clean controls; one pair supplies 96% of the loss signal. Details: `08_Independent_Validation/MAMMAL_OUTCOME.md`. The plan as written before opening follows.*

Plan, scripts and hashes in `08_Independent_Validation/FROZEN_PLAN_MAMMAL_ALIGNMENTS.md`: 22 autosomes, up to 18 pairs, same-species controls, competing predictions for a terminal pattern and a gradient, power 56–97% depending on the true effect. Before any mammal data, a hashed addendum (`FROZEN_PLAN_MAMMAL_ALIGNMENTS_ADDENDUM.md`) corrected a bootstrap that collapsed repeated pairs, made the calibrated null a second gate for any loss claim, added completeness checks and a second implementation, and restated power at the Holm threshold (43–52% for a bird-sized effect): a negative result will not rule out such an effect.

### 13. Coverage across lineages
The gene-placement pattern is present in all 15 animal and land-plant sets tested (six under frozen plans), with effect sizes from 0.016 (birds, set 2) to 0.30 (amphibians, set 3), and absent in same-species controls; it fails in fungi (−0.078). The claim about loss rests on birds alone. Detectable effects, the terminal-or-gradient pattern and untested lineages are in `08_Independent_Validation/COVERAGE_MATRIX.md`.

![Coverage and calibration](../07_Figures_and_Visualizations/figure_I_coverage_and_calibration.png)

**Figure 6.** **a**, Agreement of gene-placement shifts across chromosomes per set with pair-bootstrap 95% intervals; grey ticks show the agreement detectable with 80% power. **b**, The bird loss statistic W2 against five nulls (frozen sign flips; Beta split; share permutation within strata of local total, 3, 5 and 10 strata; no pseudocount). **c**, Same-species controls on human: net length and loss.

## A second implementation

A separate program, in another language, was written from the claim and not from the code. It uses no regions and no regression: only the share of a chromosome's length that lies within the outer fifths of its shared genes, and one species pair per family.

| Claim | Result |
|---|---|
| Chromosomes agree, 12 groups pooled | **Confirmed**, 180 pairs, P = 0.00005 |
| Chromosomes agree, moths, from raw tables | **Confirmed**, 22 pairs, P = 0.0002 |
| Single groups | Confirmed in fishes, squamates, amphibians, sharks, other insects. **Not confirmed** in birds, mammals, reptiles or plants |
| The index is inherited (half of A's chromosomes against the other half of B's) | **Confirmed pooled** (P = 0.001), in insects (P = 0.005) and moths (P = 0.02). Close in fishes (0.06) and mammals (0.05). **Not in birds** (0.55) |

This measure is cruder and has less power. It was still written by the same AI.

## Rival explanations

| Explanation | What it predicts | Verdict |
|---|---|---|
| Assembly or annotation error | Shared shift between assemblies of one species | Rejected for modern assemblies |
| Genome size alone | No inheritance once size is removed | Rejected in six of seven sets; fits bird set 2 |
| Relatives sequenced by one project | No prediction from other centres | Rejected in vertebrates; not testable in moths |
| Local inheritance of neighbouring DNA | No prediction between different chromosomes | Rejected (frozen) |
| Centromeres near one end | Two ends of a chromosome unrelated | Rejected in dense maps and in moths. Fits plants in part. Still favoured by the sparse vertebrate maps |
| Recent repeats | Repeats gather at the end that grew | Not supported; test had limited power |
| Recombination | Length and GC shift together | Not supported |
| Differences in deletion near ends and middles | Placement of loss agrees across chromosomes | **Marginal in birds**: frozen pass (P 0.0057), calibrated null P 0.03–0.09; frozen mammal test failed |
| Two global rates of gain and loss on one landscape | Rates at centres predict shifts elsewhere | **Rejected** (frozen) |
| Fragmented short-read assemblies | Shift follows fragmentation | **Explains gains** in bird alignments; not losses |

## What was known before

The idea that a genome has one characteristic placement for its repetitive DNA is old (see the introduction). In most plant genera with five or more species studied, the general banding pattern was fairly well conserved (Guerra 2000), which is an early, informal sign of inheritance. What we did not find is a test of whether *differences between related species* coincide across chromosomes, a measure for the ordinary DNA between genes, or a prediction of one species from others. Other close neighbours exist. For recombination, [Brazier & Glémin 2022](https://doi.org/10.1371/journal.pgen.1010141) treat crowding toward the ends as a quantity that differs among 57 plant species. [Cicconardi et al. 2021](https://doi.org/10.1093/molbev/msab185) show GC and repeats rising toward the ends of *Heliconius* chromosomes, fused ones included. [Cicconardi et al. 2023](https://doi.org/10.1038/s41467-023-41412-5) reconstruct genome size on the tree of heliconiine butterflies, without position. [Liu et al. 2023](https://doi.org/10.1186/s12870-023-04644-7) judge from plots that most oat chromosome arms expanded evenly. Centromere drive has been proposed to shape chromosome and genome size in plants ([Plačková et al. 2024](https://doi.org/10.1093/aob/mcae149)). [Aqil et al. 2026](https://doi.org/10.1093/gbe/evag043) find that landscapes of segmental duplications differ between species more than the tree predicts. The figure of amplified regions by position in the supplement of Seixas et al. 2021 is now known to us from the authors' published script: one curve, pooled over all species and chromosomes, with no test. Our search was finite. See `10_Literature_and_Novelty/PRIOR_ART_MATRIX.md`.

## New predictions

1. In a new vertebrate order, the index of one half of the chromosomes will predict the other half with r above 0.5 over at least 30 species.
2. Sister birds whose recombination maps differ in crowding toward the ends will differ in loss placement in the same direction. Long-read assemblies of the same birds will keep the loss result and lose most of the gain result.
3. In plants, the shift will concentrate at the end nearer the centromere once centromeres are mapped.
4. New assemblies of species already used will change their index by less than one fifth of its spread within the group.
5. Adding bird genomes will keep the link to region length. If it also explains everything in further bird sets, birds are a case of one growth dial, and our trait reading does not apply to them.

## Claims, one by one

| Claim | What exactly was found | Known before | Evidence it is new | Rival explanations left | What would refute it | Still needed |
|---|---|---|---|---|---|---|
| Chromosomes of a species pair shift in the same direction | 56% of chromosome pairs, 15 groups, 72 analyses; 60% in dense maps; frozen passes in new lineages | Heterochromatin at equal places on all chromosomes of a species (1933 on); whole chromosomes grow together in plants | No test of *differences between sisters* across chromosomes found | Shared batch effects in genomes from one project; fragmentation (birds) | Same-species assemblies agreeing as much as species do; no agreement in long-read-only data | Replication by others with long-read assemblies |
| A third to a half of the shift is genome-wide | Noise-free estimators 34–52% | No number found | – | Definition of "specific" | – | An agreed definition |
| Placement is inherited | Half a genome predicts the other half; relatives predict species across data sets and methods (genes and alignments) | Bands were "fairly well conserved" within plant genera (informal) | No prediction on a tree found | Shared projects (excluded in vertebrates); genome size (partly) | A replaced assembly moving the index as much as its spread among relatives | Prediction of species before release, publicly registered |
| Beyond genome size | Six of seven sets; fishes and mammals across sets | – | – | Size measured badly; co-evolution | Fails in new birds (it did) | Frozen test in new fishes and mammals |
| Where DNA is lost differs between sisters, with a weak tendency shared by chromosomes | Birds, frozen, P = 0.0057 | Human against mouse (Buckley et al. 2018) | Many lineages, agreement across chromosomes | Assembly artefacts not caught by contiguity | No agreement in long-read assemblies of the same birds | Long-read birds; mammals |

## Methods

- **Regions.** Stretches between conserved single-copy genes that are neighbours. Sources: published BUSCO positions for Lepidoptera, NCBI Gene positions otherwise, Ensembl 116 for full maps.
- **Species pairs.** Closest relatives first, sharing no branch with an earlier pair. Trees: Lepidoptera, Wright et al. 2024; fishes, [Rabosky et al. 2018](https://doi.org/10.1038/s41586-018-0273-1); birds, [Claramunt et al. 2025](https://doi.org/10.1016/j.cub.2025.07.004); mammals, [Upham et al. 2019](https://doi.org/10.1371/journal.pbio.3000494). Other groups: at most one pair per node of the NCBI taxonomy.
- **Shift.** Within each chromosome and pair: log length ratio (clipped at its 5th and 95th percentiles) on centred log length and closeness to the end, at least 8 regions. Slopes are weighted by precision.
- **Shared part, variance model.** Restricted maximum likelihood with a shared and a chromosome-specific variance, both scaled to the pair's regional variance, sampling variances from the regressions, and a **mean fixed at zero**. Which species of a pair comes first is arbitrary, so the mean shift over pairs is zero by construction; a free mean changes the median by one point. Intervals: bootstrap over pairs (60 samples at first; 1,000 give 38%, 32–45%). Pooling: random effects.
- **Shared part, no noise model.** The regions of a chromosome are dealt to two sets in alternating blocks. Products of the two slopes of one chromosome estimate the whole variance of shifts, products across chromosomes the shared part. Weights depend on the design only.
- **Alignments.** UCSC nets, level-1 fills and level-2 gaps; net, loss and gain per window as in `132_nets_test.py`; a uniform rate difference cancels in the slope only without a pseudocount; with the 500-base pseudocount it does not, and calibrated permutation nulls are reported (`155`). Tested by sign flips of chromosomes, the index by permutation on the tree of Claramunt et al. 2025. Code was checked first on synthetic alignments with known answers.
- **Direction.** For n chromosomes of which k shift up: 1 − 2k(n−k)/(n(n−1)), averaged over pairs. Null: fair independent signs.
- **Index.** Per species: region length relative to the species mean and the region mean, on mean closeness to the end, region length held constant. Standard errors leave out one chromosome at a time.
- **Prediction.** Brownian motion on the tree plus the known errors. Nulls for prediction across sets simulate the trait on the tree, so that shared ancestry of the target species is accounted for.
- **Size.** Mean relative region length on the half of the chromosomes not used for the index. Medians over 16 to 20 random splits. Phylogenetic regression with intercepts per chromosome.
- **Inheritance beyond size** (script 124). Each species is predicted from all *other* species, index from one half of the chromosomes, target from the other. The null permutes species over the tree, 2,000 times, with the same permutations for every split.
- **Choice of null.** To ask whether chromosomes agree, flip chromosomes. To ask whether two quantities are linked, flip whole species pairs. To ask about inheritance, simulate or permute on the tree.

## Frozen predictions: full score

| Round | Passed | Failed or not met |
|---|---|---|
| Insects, amphibians, plants | O1, O2, O3, P1, P2, P3 | P4 |
| Fusions in fishes and birds | – | F1, F2 |
| New lineages | L1–L7, E1, E2 (L5 and L7 weak) | – |
| Base composition | G1, G3 | G2 (passed as written, with a wrong null) |
| Repeats | – | R1, R2, R3 |
| Two ends | T1; T2 narrowly | **T3**, the one that mattered |
| Across data sets | X1–X3 (flawed design) | – |
| Across data sets, strict | Y1–Y3 | – |
| Fungi | U3 (control) | **U1, U2, U4** |
| Bird alignments | W2, W3, W4; controls for loss and gain | **Net-length control**; W1 passed but cannot be relied on |
| Two dials | – | **D1, D2, D3** |

Earlier rounds are in `CLAIMS_LEDGER.md`. E2 tested a two-class model against a steady share. It passed, but a continuum fits better.

## Limitations

- The cause is not established. Net change is all we see; gain and loss are not separated.
- All work was done by one AI on public data. No one else has repeated it. Plans were hashed on this machine, not in a public registry.
- Only regions not broken by rearrangement can be followed.
- How much is shared cannot be given as one number without saying what counts as specific to a chromosome.
- Trait models assume the published trees. Gradual change is a description, not evidence about tempo.
- Fungi gave no support. Whether the trait is absent there or too small to see is open.
- Birds are the weak point. Their pairs carry little signal, the second program does not confirm them, and in set 2 the index cannot be told from size.
- The bird alignment result lives in the outermost megabase at one end of the chicken chromosomes and may reflect incomplete short-read assembly there.
- The alignment test covers birds only, aligned to one reference. Most of the bird genomes are short-read assemblies from a few projects.
- Batch effects were tested by contig length, year and sequencing centre. The moth genomes come almost all from one centre, so this cannot be excluded there. Annotation software was not controlled in one test, though two annotation sources agree.

## What was withdrawn

- **"Episodes"** and **"at once".** The first named a separate class of events that the data do not support. The second implied timing that comparisons of living species cannot show.
- **"The effect is small."** The correlation was diluted by noise.
- **"39% is shared."** True under one model with noise set too low. We now give a range, a third to a half.
- **"Not found before" for the general idea.** Equal placement of heterochromatin on all chromosomes of a species has been known to cytologists since 1933. We had missed that literature.
- **"Growth explains none of it."** True for close pairs in most groups, false for birds over the whole tree.
- **"Both ends."** Not settled in sparse maps.

## References

- Aqil, Islam, Hach et al. (2026). Genomes From 117 Vertebrate Species Reveal Rapidly Evolving Segmental-Duplication Landscapes. *Genome Biology and Evolution*. [10.1093/gbe/evag043](https://doi.org/10.1093/gbe/evag043)
- Brandham, Doherty (1998). Genome Size Variation in the Aloaceae, an Angiosperm Family Displaying Karyotypic Orthoselection. *Annals of Botany*. [10.1006/anbo.1998.0742](https://doi.org/10.1006/anbo.1998.0742)
- Brazier, Glémin (2022). Diversity and determinants of recombination landscapes in flowering plants. *PLOS Genetics*. [10.1371/journal.pgen.1010141](https://doi.org/10.1371/journal.pgen.1010141)
- Buckley, Kortschak, Adelson (2018). Divergent genome evolution caused by regional variation in DNA gain and loss between human and mouse. *PLOS Computational Biology*. [10.1371/journal.pcbi.1006091](https://doi.org/10.1371/journal.pcbi.1006091)
- Cicconardi, Lewis, Martin et al. (2021). Chromosome Fusion Affects Genetic Diversity and Evolutionary Turnover of Functional Loci but Consistently Depends on Chromosome Size. *Molecular Biology and Evolution*. [10.1093/molbev/msab185](https://doi.org/10.1093/molbev/msab185)
- Cicconardi, Milanetti, Pinheiro de Castro et al. (2023). Evolutionary dynamics of genome size and content during the adaptive radiation of Heliconiini butterflies. *Nature Communications*. [10.1038/s41467-023-41412-5](https://doi.org/10.1038/s41467-023-41412-5)
- Claramunt, Sheard, Brown et al. (2025). A new time tree of birds reveals the interplay between dispersal, geographic range size, and diversification. *Current Biology*. [10.1016/j.cub.2025.07.004](https://doi.org/10.1016/j.cub.2025.07.004)
- Guerra (2000). Patterns of heterochromatin distribution in plant chromosomes. *Genetics and Molecular Biology*. [10.1590/S1415-47572000000400049](https://doi.org/10.1590/S1415-47572000000400049)
- Haenel, Laurentino, Roesti, Berner (2018). Meta-analysis of chromosome-scale crossover rate variation in eukaryotes and its significance to evolutionary genomics. *Molecular Ecology*. [10.1111/mec.14699](https://doi.org/10.1111/mec.14699)
- Hardison, Roskin, Yang et al. (2003). Covariation in Frequencies of Substitution, Deletion, Transposition, and Recombination During Eutherian Evolution. *Genome Research* 13 13-26. [10.1101/gr.844103](https://doi.org/10.1101/gr.844103)
- Kapusta, Suh, Feschotte (2017). Dynamics of genome size evolution in birds and mammals. *PNAS* 114 E1460-E1469. [10.1073/pnas.1616702114](https://doi.org/10.1073/pnas.1616702114)
- Kim, Lee, Ko et al. (2022). False gene and chromosome losses in genome assemblies caused by GC content variation and repeats. *Genome Biology*. [10.1186/s13059-022-02765-0](https://doi.org/10.1186/s13059-022-02765-0)
- Liu, Ye, Li et al. (2023). Genome-wide expansion and reorganization during grass evolution: from 30 Mb chromosomes in rice and Brachypodium to 550 Mb in Avena. *BMC Plant Biology*. [10.1186/s12870-023-04644-7](https://doi.org/10.1186/s12870-023-04644-7)
- Nam, Ellegren (2012). Recombination Drives Vertebrate Genome Contraction. *PLoS Genetics* 8 e1002680. [10.1371/journal.pgen.1002680](https://doi.org/10.1371/journal.pgen.1002680)
- Peona, Weissensteiner, Suh (2018). How complete are "complete" genome assemblies? An avian perspective. *Molecular Ecology Resources*. [10.1111/1755-0998.12933](https://doi.org/10.1111/1755-0998.12933)
- Plačková, Bureš, Lysak et al. (2024). Centromere drive may propel the evolution of chromosome and genome size in plants. *Annals of Botany*. [10.1093/aob/mcae149](https://doi.org/10.1093/aob/mcae149)
- Rabosky, Chang, Title et al. (2018). An inverse latitudinal gradient in speciation rate for marine fishes. *Nature* 559 392-395. [10.1038/s41586-018-0273-1](https://doi.org/10.1038/s41586-018-0273-1)
- Schweizer, Loidl (1987). A model for heterochromatin dispersion and the evolution of C-band patterns. *Chromosomes Today*. [10.1007/978-94-010-9166-4_7](https://doi.org/10.1007/978-94-010-9166-4_7)
- Seal, Rees (1982). The distribution of quantitative DNA changes associated with the evolution of diploid Festuceae. *Heredity*. [10.1038/hdy.1982.84](https://doi.org/10.1038/hdy.1982.84)
- Seixas, Edelman, Mallet (2021). Synteny-Based Genome Assembly for 16 Species of Heliconius Butterflies, and an Assessment of Structural Variation across the Genus. *Genome Biology and Evolution* 13 evab069. [10.1093/gbe/evab069](https://doi.org/10.1093/gbe/evab069)
- Talbi, Turner, Malinsky (2024). Rapid evolution of recombination landscapes during the divergence of cichlid ecotypes in Lake Masoko. *Evolution*. [10.1093/evolut/qpae169](https://doi.org/10.1093/evolut/qpae169)
- Upham, Esselstyn, Jetz (2019). Inferring the mammal tree: Species-level sets of phylogenies for questions in ecology, evolution, and conservation. *PLOS Biology* 17 e3000494. [10.1371/journal.pbio.3000494](https://doi.org/10.1371/journal.pbio.3000494)
- Wright, Stevens, Mackintosh et al. (2024). Comparative genomics reveals the dynamics of chromosome evolution in Lepidoptera. *Nature Ecology & Evolution* 8 777-790. [10.1038/s41559-024-02329-4](https://doi.org/10.1038/s41559-024-02329-4)
