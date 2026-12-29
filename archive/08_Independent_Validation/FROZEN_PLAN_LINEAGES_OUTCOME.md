# Outcome of FROZEN_PLAN_LINEAGES.md and its two addenda

Opened 20 December 2026, 15:25 UTC, after all hashes were checked. Tables: `lineages_test.csv`, `lineages_episodic.csv`, `lineages_pair_level.csv`.

| | Prediction | Result | Verdict |
|---|---|---|---|
| L1 | Sharks and rays: shifts coincide | 0.065 (0.000–0.137), 10 pairs, P = 0.0006 | **Passed** |
| L2 | Reptiles | 0.089 (0.013–0.175), 15 pairs, P = 0.0005 | **Passed** |
| L3 | Amphibians, new species | 0.296 (0.046–0.497), 4 pairs, P = 0.0001 | **Passed** |
| L4 | Invertebrates pooled | 0.156 (−0.064 to 0.366), 9 pairs, P = 0.0077 | **Passed**, but the interval over pairs includes zero |
| L5 | Gene lengths go with gaps on other chromosomes | 0.052 (0.004–0.109), P = 0.0001 | **Passed** as frozen |
| L5, pair level (the test that counts) | same | P = 0.045, rank correlation 0.56 (P = 0.01), 29 pairs | **Passed, narrowly.** Present in reptiles (P = 0.045); absent in sharks (−0.01, P = 0.73) |
| L6 | Shuffled positions show nothing | −0.010, P = 0.81 | **Passed** |
| L7 | Share of shared to regional variance near 0.415 | 0.565 (0.098–1.279) | **Passed, but weak**: the interval is too wide to mean much |
| E1 | Heavy-tailed shifts fit better than a steady share | P = 0.0025, the smallest possible with 400 simulations | **Passed** |
| E2 | Episodic model with parameters fixed from the old groups predicts better than the steady one | gain of 3.7 log-likelihood units | **Passed** |

**Losses.** 217 species were planned. 154 had enough placed genes, and 61 pairs formed. Only 38 were usable: 29 of 29 vertebrate pairs and 9 of 32 invertebrate pairs. Invertebrate pairs dropped out mostly because their genes were too rearranged to give four chromosomes with eight regions.

**Older statistic,** as promised: sharks 0.035 (P = 0.012), reptiles 0.042 (P = 0.010), amphibians 0.304 (P = 0.0002), invertebrates 0.117 (P = 0.018).

**Length shift** (long against short regions) was not predicted. It appears in sharks (0.15), amphibians (0.23) and invertebrates (0.16), and not in reptiles (−0.01, P = 0.59).
