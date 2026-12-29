# Coverage matrix: where shared placement shifts have been tested

Built by `156_coverage_matrix.py` from earlier tables. No new data was used. Full columns are in `06_Reproducible_Code/tables/coverage_matrix.csv`. Figure: `07_Figures_and_Visualizations/figure_I_coverage_and_calibration.png`.

Two separate claims are tracked (see `PLAN_CROSS_LINEAGE_EXPANSION.md`):
- **Q1, placement.** The chromosomes of a species pair shift genes and inter-gene regions toward ends or middles in the same direction more often than chance. Gene annotations.
- **Q2, loss.** The DNA that is *lost* is what shifts. Alignment nets. Birds only so far.

## How to read the columns

- **Agreement.** The coordination statistic: average product of normalised shifts of different chromosomes of the same pair. Precision-weighted statistic for the lineage, plant and fungal sets. One-sided sign-flip P.
- **80% detectable.** 2.49 × the sign-flip null SD, i.e. the agreement this set could detect with 80% power at one-sided 5%. This is a normal-approximation proxy, not a simulation.
- **Outer 10% removed.** The same statistic with regions within 10% of an end dropped. "Gradient" means it survives (P < 0.05). "Terminal or too sparse" means it does not. Sparse sets lose most of their leverage when the ends are cut, so the two readings cannot be separated there.
- **Sign agr.** The share of chromosome pairs whose shifts point the same way (0.5 = chance).
- **Shared.** Shared share of regional variance (noise not modelled; read as a range, not a point).

## Q1, placement (gene annotations)

| Set | Taxa | Pairs | Agreement | P | 80% detectable | Outer 10% removed | P | Pattern | Sign agr. | Shared |
|---|---|---|---|---|---|---|---|---|---|---|
| lep | Butterflies, moths | 104 | 0.126 | <0.001 | 0.012 | 0.102 | <0.001 | gradient | 0.567 | 0.47 |
| fishes | Ray-finned fishes, set 1 | 48 | 0.106 | <0.001 | 0.022 | 0.039 | <0.001 | gradient | 0.557 | 0.35 |
| fishes_new | Ray-finned fishes, set 2 | 54 | 0.098 | <0.001 | 0.022 | 0.074 | <0.001 | gradient | 0.555 | 0.31 |
| birds | Birds, set 1 | 28 | 0.034 | 0.001 | 0.025 | −0.015 | 0.92 | terminal or too sparse | 0.525 | 0.53 |
| birds_new | Birds, set 2 | 27 | 0.016 | 0.038 | 0.022 | −0.003 | 0.60 | terminal or too sparse | 0.519 | 0.23 |
| mammals | Mammals, set 1 | 43 | 0.027 | 0.006 | 0.023 | 0.018 | 0.038 | gradient | 0.542 | 0.33 |
| mammals_new | Mammals, set 2 | 24 | 0.134 | <0.001 | 0.030 | 0.004 | 0.33 | terminal or too sparse | 0.601 | 0.68 |
| dense maps | Mammals, Ensembl, between species | 41 | 0.167 | <0.001 | 0.022 | 0.110 | <0.001 | gradient | – | – |
| dense maps, control | Mammals, same species, two assemblies | 12 | −0.010 | 0.71 | 0.043 | −0.005 | 0.57 | none (as required) | – | – |
| squamates | Lizards, snakes | 7 | 0.200 | <0.001 | 0.075 | 0.244 | <0.001 | gradient | 0.615 | 0.28 |
| reptiles3 | Lizards, snakes, turtles, crocodiles (frozen L2) | 15 | 0.089 | <0.001 | 0.047 | 0.015 | 0.18 | terminal or too sparse | 0.564 | 0.42 |
| amphibians | Amphibians, set 1 | 7 | 0.168 | <0.001 | 0.093 | 0.039 | 0.13 | terminal or too sparse | 0.631 | 0.34 |
| amphibians3 | Amphibians, set 3 (frozen L3) | 4 | 0.296 | <0.001 | 0.122 | 0.175 | 0.005 | gradient | 0.587 | 0.37 |
| sharks | Sharks, rays, chimaeras (frozen L1) | 10 | 0.065 | <0.001 | 0.036 | 0.066 | <0.001 | gradient | 0.533 | 0.20 |
| insects | Flies, bees, wasps, ants, beetles | 37 | 0.083 | 0.002 | 0.059 | 0.086 | 0.002 | gradient | 0.563 | 0.37 |
| invertebrates | Arachnids, crustaceans, molluscs, cnidarians, echinoderms, worms, sponges, pooled (frozen L4) | 9 | 0.156 | 0.008 | 0.136 | 0.075 | 0.096 | terminal or too sparse | 0.560 | 0.74 |
| plants | Flowering plants (frozen P1) | 30 | 0.157 | <0.001 | 0.057 | 0.131 | <0.001 | gradient | 0.594 | 0.49 |
| **fungi** | **Ascomycetes, basidiomycetes (frozen U1)** | **17** | **−0.078** | **0.97** | 0.112 | – | – | **failed; opposite sign** | – | – |

## Q2, loss (alignment nets, birds on chicken galGal6)

| Test | Pairs | Value | P | Status |
|---|---|---|---|---|
| W1 net length | 26 | 0.083 | <0.001 | Passed; **control failed** (0.137, P 0.039, driven by mouse) |
| W2 loss, frozen | 26 | 0.049 | 0.0057 | Passed frozen test; loss control clean (−0.058, P 0.81) |
| W2 against the calibrated pseudocount null | 26 | 0.049 | 0.033–0.073 (0.088 without pseudocount) | **Marginal** |
| W2, high-coordinate end only (matched chromosomes) | 26 | 0.072 | 0.0004 | One end |
| W2, low-coordinate end only | 26 | 0.006 | 0.35 | Absent |
| W3 gain | 26 | 0.055 | 0.001 | Follows assembly fragmentation (r 0.82); probably artefact |
| Mammals on hg38, loss (M1) | 11 | 0.051 | 0.022; Holm 0.065 | **Failed**; one pair carries it |
| Mammals on hg38, net length (M3) | 11 | 0.217 | 0.0001 | Control clean; no pass rule; supports Q1 without genes |

## Exceptions, examined as closely as confirmations

| Exception | What is known | Candidate explanations | Status |
|---|---|---|---|
| **Fungi**, the only negative set | −0.078. Pair bootstrap −0.125 to −0.024. Two-sided P 0.08, against both sign flips and a pipeline-calibrated null (null centre 0.004; `159`). 15 of 17 pairs negative, against 10.9 expected (P 0.026, post hoc). No single pair drives it. Only 8.8% of fungal chromosomes have \|t\| > 2, against 8–48% in the other sets. Median 7 chromosomes and 10 traceable regions per chromosome | Rearrangement breaks neighbour relations (Epichloë: Quenu et al. 2022). Shifts near noise. A compositional constraint was searched for and not found | **Not detected; weak opposite tendency possible, unconfirmed.** Claim limited to animals and land plants |
| **Birds**: weakest sets (0.016–0.034) | Near the detection limit; vanish without end windows; loss version marginal | Conserved bird karyotypes with few rearrangements; microchromosomes; GC-rich, often incompletely assembled ends | GC and contiguity do not account for loss (below). Effect is small |
| **Same-species controls** | Flat in dense maps (−0.010), and for loss on alignments | Required for validity | Pass |
| **Net-length control on alignments** | Failed (P 0.039) | Mouse mm10/mm39 has median \|net\| = 0 per window; normalised shifts come from a few windows | Explained, not rescued. Net results are not interpreted |

### Can GC-rich or poorly assembled ends explain the bird loss signal? (`157`, `158`; exploratory)

- Chicken window GC (gene bodies, Ensembl): both ends are GC-rich (49.6% and 51.9% against 43.1% at the centre; ±0.5 Mb). Loss agreement is found at only one end, so GC alone cannot produce the asymmetry.
- Across the 16 chromosomes, oriented loss shifts correlate *negatively* with the GC shift (r −0.43, P 0.09; high end r −0.24, P 0.36). The artefact predicts a positive correlation.
- Regressing a covariate out per pair changes the statistic even when the covariate is random. The old form used in `140` raised W2 from 0.049 to about 0.12 with random covariates, so its "survives contiguity" row is superseded. With calibrated adjustment (`158`), GC, fragmentation and unknown bases each remove no more agreement than randomly permuted covariates with the same values: GC 95%, fragmentation 81%, unknown bases 40% of random covariates removed more.
- **Limit:** the GC proxy is chicken gene-body GC on a different assembly version. Species-specific missing GC-rich sequence is only indirectly addressed, through the fragmentation and unknown-base measures.

## Untested lineages

- **Animals:** lampreys and hagfish; lungfish, coelacanth; tunicates, lancelets; monotremes and marsupials, as separate sets; nematodes; flatworms, rotifers, tardigrades; ctenophores, placozoans; cephalopods, as a separate set; Diptera, Hymenoptera, Coleoptera, as separate sets.
- **Other eukaryotes:** green, red and brown algae; diatoms; oomycetes; apicomplexans; kinetoplastids; amoebozoans; ciliates; choanoflagellates.
- **Q2 (loss) everywhere except birds.**

Feasibility and order are in `PLAN_CROSS_LINEAGE_EXPANSION.md`. Groups with fewer than 5 usable chromosome-level pairs will be recorded as untestable, not as failures.

## Present answer to "general principle, lineage-specific process or artefact?"

- **Q1:** Present in every animal and land-plant set tested: 15 sets, 6 under frozen plans, with same-species controls flat. **Absent in fungi.** Effect sizes vary tenfold, from birds (0.02–0.03) to amphibians and squamates (0.17–0.30). On present evidence it is a **widespread feature of animal and plant genomes, not yet shown to be universal among eukaryotes**. Artefact explanations tested so far (assembly version, annotation, random labels, same-species controls) fail to produce it.
- **Q2:** Not established. **Birds marginal; the frozen mammal test failed.**
