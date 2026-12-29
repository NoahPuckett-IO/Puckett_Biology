# Chromosomes are not the unit on which genome size evolves

*Draft, 20 December 2026. Analysis and text by Claude (Anthropic). Not peer reviewed.*

## Abstract

Related species can differ greatly in genome size while each chromosome keeps a similar share of the total. Is chromosome size itself controlled? We followed the lengths of 344 to 4,956 conserved gene-to-gene regions per dataset in butterflies and moths, fishes, birds, mammals and squamate reptiles. We repeated the fish, bird and mammal work in 213 species and about 3,000 genes not used before.

Size changes are shared between neighbouring regions (correlation 0.20 to 0.51) and fade with distance. In fishes, mammals and Lepidoptera, little or nothing is shared beyond about 1% of the genome, even on the same chromosome. If chromosomes were regulated, gains in one part would be offset elsewhere. In simulations, offsetting half of each chromosome's change gives a variance ratio of 0.71 to 0.91. Observed ratios were 0.91 to 1.70. The single value below 1, in fishes, did not repeat in 94 new species.

Instead, change is organised by *position*. In fishes and Lepidoptera, regions near chromosome ends grow and shrink together across different chromosomes, and opposite to the middles. A prediction frozen in advance found the same in squamates. Only Lepidoptera show levelling off of relative size; vertebrate regions drift. Stable chromosome proportions therefore need no chromosome-level control. They can emerge from many partly independent local changes averaging out.

## Why this matters

Our earlier work found that chromosome proportions in Lepidoptera behave as if held near a set point. That invites the idea of a preferred chromosome size. The idea makes a testable prediction: **compensation**. If one part of a chromosome expands, another must shrink, so distant regions on the same chromosome should be negatively correlated. Compensation between chromosomes has been proposed as a possibility for *Drosophila* ([Stanek et al. 2025](https://doi.org/10.1093/molbev/msaf304), read in part).

## Results

### 1. Size change is local

![Local, not chromosomal](../07_Figures_and_Visualizations/figure_A_local_not_chromosomal.png)

**Figure A.** **a**, Correlation of relative size change between regions on the same chromosome, by distance. Dotted line: 1% of the genome, the cut-off for "distant". **b**, Variance of whole-chromosome change divided by that expected from local sharing alone, with 95% intervals. Crosses: median in simulations where half of each chromosome's change is offset (simulated for vertebrates only). Open symbols: species, or for squamates region lengths, not analysed before. The new Lepidoptera use a setting chosen after the planned one failed (see section 5).

| Dataset | Species | Regions | Neighbours | Distant, same chromosome | Variance ratio |
|---|---|---|---|---|---|
| Lepidoptera | 209 | 1,212 blocks | 0.20 (0.18–0.24) | 0.005 (−0.01 to 0.03) | 1.30 (1.17–1.41) |
| Fishes | 64 | 344 | 0.23 (0.17–0.30) | −0.046 (−0.07 to −0.02) | 0.91 (0.81–0.98) |
| Fishes, new | 94 | 733 | 0.27 (0.24–0.30) | −0.013 (−0.03 to 0.004) | 1.03 (0.90–1.14) |
| Birds | 57 | 591 | 0.31 (0.26–0.34) | 0.148 (0.07–0.19) | 1.08 (0.83–1.45) |
| Birds, new | 60 | 975 | 0.30 (0.27–0.33) | 0.112 (0.07–0.15) | 1.70 (1.34–2.02) |
| Mammals | 89 | 682 | 0.29 (0.26–0.33) | 0.047 (0.02–0.08) | 1.06 (1.00–1.14) |
| Mammals, new | 59 | 963 | 0.33 (0.30–0.36) | 0.041 (0.01–0.07) | 1.18 (1.06–1.29) |
| Squamates | 20 | 680 | 0.51 (0.44–0.58) | 0.128 (0.05–0.18) | 1.63 (1.15–2.00) |

Regions on different chromosomes were uncorrelated on average (−0.001 to 0.021).

Birds and squamates differ. Distant regions on one chromosome still share about 0.11 to 0.15. In birds, removing trends with region length, position and chromosome length reduces this to 0.03 to 0.04, so most of it follows such genome-wide trends. A modest chromosome-wide component also exists in Lepidoptera (ratio 1.30) and mammals.

### 2. No compensation, with adequate power in fishes and birds

We simulated change on the real regions, species and trees.

| Simulated rule | Fishes | Birds | Mammals |
|---|---|---|---|
| Local change only: interval wrongly below 1 | 3% | 7% | 3% |
| Half of chromosome change offset: detected | 100% | 85% | 50% |

In mammals a single dataset has only moderate power, but both intervals lie above the 0.91 expected under regulation.

The first fish dataset met our rule for compensation. We froze a replication plan before opening new data, and the signal did not repeat.

### 3. Coordination follows position, not chromosome

Fish regions at the widest separations (over 2% of the genome) were weakly negative in both datasets. Comparing only regions on **different** chromosomes explains much of this: ends correlate with ends (0.08 and 0.12), and ends correlate negatively with middles (−0.05 and −0.06).

![Set point and ends](../07_Figures_and_Visualizations/figure_B_set_point_and_ends.png)

**Figure B.** **a**, Half-life of a size deviation in Lepidoptera by region size. **b**, Support for a set point over drift for single regions, against 20 drift simulations with uneven branch rates. **c**, End–end minus end–middle correlation, using only pairs on different chromosomes (95% intervals). Ends are the outer 15% on either side.

The contrast was 0.12 (0.09–0.15) in Lepidoptera, 0.13 (0.08–0.21) in fishes and 0.17 (0.12–0.24) in new fishes. It was weak in mammals (0.04 and 0.05) and not detected in birds.

**Frozen confirmation.** The pattern had been found by exploration, so we tested it in squamates, whose region lengths had never been analysed. A power check with the same code came first: no false positives in 40 simulations without an effect, and 100% detection of a fish-like effect. The contrast was 0.08 (0.03–0.17), and 0.08 (0.03–0.15) after removing trends with region and chromosome length. Both predictions passed.

Tiny chromosomes do not explain why birds lack the pattern. On their larger chromosomes alone, birds still show none (−0.004 and 0.006), while squamates (0.10, 0.04–0.16) and new fishes (0.22, 0.10–0.38) do. This check was exploratory. Removing trends with region length and chromosome length left it almost unchanged in fishes and lowered it to 0.09 in Lepidoptera.

Repeats are already known to be denser near chromosome ends in some species, for example a weevil ([Van Dam et al. 2021](https://doi.org/10.1371/journal.pgen.1009745), not read in full). What appears new is that ends *change size together over evolution*, across chromosomes.

### 4. A set point in Lepidoptera only

In Lepidoptera, relative sizes level off at every scale from 35 kb to 5 Mb, with half-lives of 0.08 to 0.21 branch-length units. Support was 159 AIC units for single regions, against at most 11 in drift simulations. Replacing substitution branch lengths with two time-like versions of the tree changed little (gains of 413 to 466 at the 250 kb scale, against 545 originally), so a wrong molecular clock does not explain it.

In vertebrates, drift fitted as well. The tests could detect a half-life of half the tree's depth in every group, but not one longer than about 1.5 times the depth. The first bird dataset passed our frozen rule on its first run (103 against 37), failed when the simulations were redrawn (103 against 116), and failed in new species (15 against 36). We do not claim a bird set point.

So the earlier set point was real for this dataset, but it belongs to **local regions**. Chromosome proportions inherit it.

### 5. Fusions: chromosome size has a weak effect

When butterfly chromosomes fuse, a size-based rule predicts that the parts lose repeats and shrink. Repeat density moved 36% of the way to the value expected for the new size (27–46%), or 20% when each fusion type counts once (9–32%). Element size responded little: a slope of −0.05 (−0.07 to −0.02) against −0.37 expected. Fusion ages are unknown, so slow adjustment cannot be ruled out.

### 6. Frozen predictions: full score

| Test | Result |
|---|---|
| V1 set point in at least 2 of 3 vertebrate groups | **Failed** (1 of 3 on the first run, 0 of 3 on repeat) |
| V2 local sharing in at least 2 of 3 | **Passed** (fishes, mammals; birds failed) |
| V3 no compensation | Birds and mammals as predicted; **fishes signalled compensation** |
| V4 same half-life at larger scale | **Failed** in birds |
| N1 neighbours share, new species | **Passed** in all three |
| N2 fish compensation repeats | **Failed**: treated as chance |
| N3, N4, N5 mammals weak, birds positive, no homeostasis | **Passed** |
| N6 bird set point repeats | **Failed** |
| I1, I2, I4 new Lepidoptera | **Not passed as planned.** Our rule needed 20 species per pair and only 22 qualified |
| I3 new Lepidoptera, no homeostasis | **Passed** |
| R1, R2 squamate ends, with and without trends removed | **Passed** |
| R3, R4 squamate neighbours share; no homeostasis | **Passed** |
| Flies, bees and wasps | Too few conserved regions (56 and 74; 100 needed) |

With the minimum lowered to 10 species, *after seeing that failure*, the new Lepidoptera agree with the first set: neighbours 0.14 (0.09–0.18), distant −0.003 (−0.02 to 0.02), ratio 1.05 (0.94–1.11), ends contrast 0.09 (0.05–0.12). This supports the result but is not a clean confirmation.

## Interpretation

A chromosome's share stays stable because it sums many regions that change partly independently. Larger sums vary less. No rule about chromosome size is needed.

This is an average statement. Large chromosome-specific events do occur, such as the expanded dot chromosome of some *Drosophila*. Absence of compensation also does not exclude limits at extreme sizes, which others have proposed for very small butterfly chromosomes ([Wright et al. 2025](https://doi.org/10.1016/j.cub.2025.08.032), not read in full).

## What was known before

- Proportional chromosome length is broadly conserved in Lepidoptera ([Wright et al. 2024](https://doi.org/10.1038/s41559-024-02329-4)).
- Relative distances between neighbouring genes agree across grasses, in a few dozen gene pairs ([Gottlieb et al. 2013](https://doi.org/10.1371/journal.pone.0054101)).
- Orthologous intron lengths stay correlated for tens of millions of years ([Yandell et al. 2006](https://doi.org/10.1371/journal.pcbi.0020015), not read in full).
- Smaller chromosomes carry denser repeats in Lepidoptera ([An & Nam 2025](https://doi.org/10.1093/gbe/evaf137), not read in full).

We found no earlier test for compensation within chromosomes, and no earlier report of end regions changing size together across chromosomes. Our searches were finite.

## Methods

**Regions.** Genes found once per species were used as anchors. Two anchors define a region if they are neighbours in at least half of the species that carry both. Lepidoptera: published BUSCO positions. Vertebrates: NCBI Gene positions of randomly drawn genes with the same symbol.
**Relative size.** Log length minus species and region averages.
**Same chromosome.** Together in at least 80% of species. Distant: over 1% of genome size apart.
**Intervals.** Bootstrap over chromosomes.
**Models.** Brownian, Ornstein–Uhlenbeck, accelerating Brownian and white noise, each with an error term, by restricted likelihood. The fast likelihood was checked against direct calculation.
**Trees.** Lepidoptera: Wright et al. 2024. Fishes: [Rabosky et al. 2018](https://doi.org/10.1038/s41586-018-0273-1). Birds: [Claramunt et al. 2025](https://doi.org/10.1016/j.cub.2025.07.004). Mammals: [Upham et al. 2019](https://doi.org/10.1371/journal.pbio.3000494).

## Limitations

- Regions that stay intact are, by design, the ones not broken by rearrangement.
- Correlations are averages over many pairs. They do not exclude strong effects on single chromosomes.
- Gaps and collapsed repeats shorten some regions. Neighbours may share such errors, which could inflate local sharing.
- The ends result was found by exploration in Lepidoptera and fishes. Its frozen confirmation rests on 20 squamate species. It is absent or weak in birds and mammals, and we do not know why.
- On dated trees, levelling off cannot be told from a recent speed-up.
- Plans were frozen and hashed on this machine, not lodged with a public registry.
