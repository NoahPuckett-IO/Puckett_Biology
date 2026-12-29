# Frozen plan: never-opened animal lineages, with a quantitative prediction

Written 20 December 2026 while gene positions were still downloading. No region length in these species has been computed.

**Species.** All 217 annotated animals in our species table that this project has never used: 23 sharks, rays and chimaeras; 38 lizards, snakes, turtles and crocodiles; 13 amphibians; 143 invertebrates (arachnids, crustaceans, molluscs, cnidarians, echinoderms, worms, sponges and 27 insects from small orders). Vertebrate genes: up to 1,200 to 1,500 symbols drawn anew with seed 20261221. Invertebrate genes: the insect list of gene descriptions.

**Pairs.** `pairwise.taxonomy_pairs`, at most one pair per taxonomic node. Species with fewer than 100 placed genes are dropped.

**Statistic.** The precision-weighted shift (`85_precision.py`, straight-line length control), 10,000 sign flips. This estimator was chosen after the older one proved unstable on chromosomes whose genes all lie near one place. The older statistic is reported beside it.

| | Prediction | Passes if |
|---|---|---|
| L1 | Sharks and rays: position shifts coincide across chromosomes | Holm-corrected one-sided p < 0.05 over L1 to L4 |
| L2 | Reptiles: the same | same |
| L3 | Amphibians: the same | same |
| L4 | Invertebrates pooled: the same | same |
| L5 | In sharks, reptiles and amphibians, the shift of GENE LENGTHS on one chromosome goes with the shift of the GAPS between genes on other chromosomes | one-sided p < 0.05 |
| L6 | Control with shuffled positions shows nothing | p > 0.05 |
| L7 | **Constant share.** Shared variance divided by regional variance is the same as in the groups already studied: 0.415 (95% interval 0.300 to 0.545) | the 95% intervals overlap, and the new interval excludes 0 |

**What would count against us.** L7 fails if the new share is far lower or higher, even when L1 to L4 pass. L5 fails if only gaps shift, which would fit an annotation artefact.

**Power.** Not simulated for these lineages. From the spread of the null, groups with 5 usable pairs or fewer can only show strong effects. Such a group will be called underpowered if it fails.

**Test script.** `88_lineages_test.py open`, hashed below with the modules it uses.
