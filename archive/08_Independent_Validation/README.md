# Validation by us, under frozen plans

Each plan has a `.sha256` file with its hash and the time it was frozen. Plans were **not** lodged with an outside registry, and no one else has repeated the work. Levels of evidence: `DISCOVERY_VALIDATION_LEDGER.md`.

| Plan | What was new | Outcome |
|---|---|---|
| `FROZEN_PLAN_REGIONS.md` | New quantity; gene positions had been downloaded before | V2 passed; V1 and V4 failed; V3 as predicted in birds and mammals, not in fishes |
| `FROZEN_PLAN_NEW_SPECIES.md` | **New species and new genes** | N1, N3, N4, N5 passed; N2 and N6 failed |
| `FROZEN_PLAN_INSECTS.md` and addendum | **New species, new clades** | I3 passed; I1, I2, I4 not passed as planned; flies and Hymenoptera below the minimum |
| `FROZEN_PLAN_REPTILES.md` | New group for this analysis; gene positions downloaded before | R1–R4 all passed |
| `FROZEN_PLAN_OTHER.md` | New groups for this statistic; flies and bees tried before with an older one | O1, O2, O3 passed |
| `FROZEN_PLAN_PLANTS.md` and addendum | **New kingdom, new download** | P1, P2, P3 passed; **P4 failed** |
| `FROZEN_PLAN_FUSIONS.md` | Partly used data, new question | **F1 failed; F2 not met** |
| `FROZEN_PLAN_LINEAGES.md` and two addenda | **Never-used lineages, new download** | L1–L7, E1 and E2 passed; L5 narrowly, L7 with a very wide interval. E2 has since been overtaken: a continuum fits better than two classes |
| `FROZEN_PLAN_GC.md` and addendum | New quantity in used species | G1, G3 passed. **G2 passed with a wrong null; counted as failed** |
| `FROZEN_PLAN_REPEATS.md` and addendum | New quantity in used species | **R1, R2 and R3 failed** |
| `FROZEN_PLAN_TWO_ENDS.md` | New question in used data | T1 passed, T2 narrowly, **T3 failed** |
| `FROZEN_PLAN_CROSS_SET.md` | New question in used data; species and genes not shared | X1–X3 passed; design flaw found afterwards |
| `FROZEN_PLAN_CROSS_SET_STRICT.md` | The same, and chromosomes not shared either | **Y1–Y3 passed** |
| `FROZEN_PLAN_ALIGNMENTS.md` | **New method (alignments, no genes), new download, 26 never-used birds** | W2 (loss), W3 (gain), W4 (inheritance) passed; W1 passed but **its control failed**; W3 afterwards found to follow assembly fragmentation. `FROZEN_PLAN_ALIGNMENTS_OUTCOME.md` |
| `FROZEN_PLAN_ALIGNMENTS_THEORY.md` | Theory: two dials on one landscape | **D1, D2, D3 failed**; theory rejected |
| `FROZEN_PLAN_FUNGI.md` and addendum | **Third kingdom, new download** | **U1, U2 and U4 failed**; control U3 as expected. Outcome and power in `FROZEN_PLAN_FUNGI_OUTCOME.md` |

**Design error in the insect plan.** The code required 20 species for each pair of regions, but only 22 new Lepidoptera qualified, so few pairs could be used. Results with a minimum of 10 (files ending `_min10`) are after the fact.
| `FROZEN_PLAN_MAMMAL_ALIGNMENTS_ADDENDUM.md` + `.sha256` | **Addendum, hashed 21 Dec 03:22 UTC, before any mammal data** | Corrected bootstrap, calibrated-null gate, completeness checks, M4 refit, ends, two implementations, eligible days |
| `FROZEN_PLAN_ALIGNMENTS_OUTCOME_ADDENDUM.md` | Ninth-round corrections to the bird outcome | Mouse drives the net control; W2 marginal against calibrated null; contiguity number withdrawn |
| `COVERAGE_MATRIX.md` | Every set tested, power, effect sizes, exceptions, untested lineages | Placement: 15 animal and plant sets pass, fungi fail; loss: birds only, marginal |
| `PLAN_CROSS_LINEAGE_EXPANSION.md` | Draft design, not frozen; runs after the mammal test | – |
| `MAMMAL_OUTCOME.md`, `MAMMAL_STATUS.md` | Outcome of the mammal test | **Failed** (Holm P 0.065) |
