# Frozen plan: a third kingdom

Written 20 December 2026, before any fungal gene position was downloaded. Fungi were never used in this project beyond chromosome counts and lengths.

**Why.** The shared shift is now read as a species trait: a genome-wide *placement index*, the slope of relative region length on closeness to the chromosome end. In the groups with a tree, the index measured on half of the chromosomes predicted the other half (r = 0.74 to 0.91 over species; 0.27 to 0.85 over independent pairs). If this is a general property of chromosomes, it should hold in fungi: small genomes, few repeats, short introns, and telomeres that cluster in the nucleus.

**Data.** All 133 annotated fungi with assembled chromosomes in our species table. Genes matched by description, using descriptions shared by at least three of six reference fungi. Regions, pairs and statistics as in `FROZEN_PLAN_LINEAGES.md` (taxonomy pairs, `85_precision.py`, at least 8 regions per chromosome and 4 chromosomes per pair). Regions shorter than 1 kb are dropped, as before.

| | Prediction | Passes if |
|---|---|---|
| U1 | Position shifts coincide across chromosomes | one-sided P < 0.05, 10,000 sign flips of chromosomes |
| U2 | The pair mean of the shift on one random half of the chromosomes predicts the other half: correlation through the origin above 0 (mean of 200 splits) | one-sided P < 0.05, signs of one half flipped for whole pairs |
| U3 | Shuffled positions show nothing | P > 0.05 |

**If it fails.** With fewer than 10 usable pairs, a failure counts as "not testable". Otherwise it limits the finding to animals and plants. Fungal regions are short, so overlap of genes and annotation noise may hide an effect.

Holm correction over U1 and U2.
