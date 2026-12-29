# What was repeated, by what, and how independent it was

**No replication by other people exists.** Everything below was done by the same AI on public data. New species under a frozen plan test the *claim*. A second program tests the *code*. Neither tests our judgement.

## Second program, written from the claim
`06_Reproducible_Code/independent/recheck.js` and `recheck_lep.js` (Node, no libraries). Different from the main code in every step: language, reader, pairs (one per family), measure (share of a chromosome's length within the outer fifths of its shared genes), and statistics.

**Do the chromosomes of a pair agree?**

| Group | Pairs | Same direction (50% expected) | P | First half of genome against second, rank correlation (P) |
|---|---|---|---|---|
| **Pooled, 12 groups** | 180 | 53.1% | **0.00005** | 0.31 (0.0002) |
| **Butterflies and moths** | 22 | 53.6% | **0.0002** | 0.62 (0.007) |
| Fishes | 39 | 53.0% | **0.0002** | 0.37 (0.02) |
| Squamates | 8 | 63.8% | **0.0001** | 0.88 (0.005) |
| Amphibians | 7 | 63.5% | **0.0001** | 0.41 (0.24) |
| Sharks and rays | 5 | 54.6% | **0.005** | 0.66 (0.20) |
| Other insects | 24 | 55.7% | **0.008** | 0.48 (0.02) |
| Reptiles, new | 5 | 51.6% | 0.15 | 0.76 (0.03) |
| Birds / set 2 | 22 / 4 | 50.8% / 49.6% | 0.17 / 0.52 | 0.12 (0.31) / – |
| Mammals / set 2 | 34 / 9 | 50.8% / 49.4% | 0.19 / 0.64 | −0.07 (0.63) / −0.54 (0.90) |
| Fishes, set 2 | 7 | 51.4% | 0.17 | 0.42 (0.12) |
| Plants | 16 | 51.1% | 0.28 | 0.05 (0.45) |

**Is it inherited?** Half of the chromosomes of one species against the *other* half of its relative, over families.

| Group | Families | Rank correlation | P |
|---|---|---|---|
| Other insects | 24 | 0.52 | **0.005** |
| Butterflies and moths | 22 | 0.44 | **0.02** |
| Mammals | 34 | 0.28 | 0.053 |
| Fishes | 39 | 0.25 | 0.063 |
| Amphibians | 7 | 0.61 | 0.079 |
| Mammals, set 2 | 9 | 0.42 | 0.13 |
| Plants | 16 | 0.15 | 0.28 |
| Birds | 22 | −0.03 | 0.55 |
| Fishes, set 2 | 7 | −0.07 | 0.58 |
| Squamates | 8 | −0.38 | 0.84 |
| **All ten combined** (Stouffer) | | | **0.001** |

**So:** the second program supports both claims in general and in moths and other insects. It does not support them in birds. It cannot decide in mammals, reptiles and plants, because it uses fewer pairs and a cruder measure.

The first run of `recheck.js` expected nine columns where the files have eight. One line was corrected, and that run's output was discarded.

## New species and lineages, main program

| What | Result |
|---|---|
| Fish, bird and mammal sets 2 | Present in all three |
| Insects, amphibians (frozen) | **Passed**, P = 0.0008 and 0.0007 |
| Land plants (frozen) | **Passed**, P = 0.0001 |
| Sharks, reptiles, new amphibians, invertebrates (frozen) | **Passed**, P = 0.0006, 0.0005, 0.0001, 0.008 |
| Prediction across data sets, strict (frozen) | **Passed** in fishes, birds and mammals |
| Fungi (frozen) | **Failed**, −0.08, P = 0.97, 17 pairs |
| Ensembl 116 full maps, 32 pairs | Present, 0.157, P = 0.0003; partly the same species |
| Two assemblies of one species, 12 pairs | Absent, as it should be |

## Other findings

| Result | Status |
|---|---|
| Fused moth chromosomes | Two sets of fusions agree (1.85, 1.88); placebo clean; frozen test in fishes and birds **failed** |
| Local sharing | Repeated in new fishes, birds and mammals |
| Fish compensation; bird set point | Not repeated; dropped |
| Lepidoptera set point | No second data set |
| Theorems | Re-derived, and checked by a second numerical route |

## External audit by a second AI (20 December 2026)
A different AI, working from **this archive**, rebuilt marker intervals, slopes, the shared fraction and a sign test with its own code (`09_Statistical_Audits/external_audit/`). It reproduced our numbers within 1 to 7 points by group, and we traced the whole gap to gene choice (`RESPONSE_TO_EXTERNAL_AUDIT.md`). This is an **independent implementation on the same data and the same species pairs**. It is computational verification, not replication: no new data, and it was shaped by reading our conclusions.

## A second kind of measurement: whole-genome alignments (birds)
Frozen test on UCSC alignment nets of 52 birds to chicken: no gene annotation, half the species never used. Code is new, apart from the shared sign-flip test and the tree-prediction core. Same AI. Results in `FROZEN_PLAN_ALIGNMENTS_OUTCOME.md`.

| Kind of check | Who | Data | Done |
|---|---|---|---|
| Computational reproducibility (same code, empty folder) | Us | Same | Yes, five rounds |
| Independent implementation, same data | Our JavaScript program; the external audit | Same | Yes |
| Independent data under frozen plans | Us | New species, new kingdoms, alignments | Yes |
| External replication | Other people | Their own | **No** |
| Peer review | – | – | **No** |
