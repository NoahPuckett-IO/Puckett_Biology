# Definitive discovery and originality ledger

22 December 2026. One row per surviving finding, then those that did not survive. The validation levels are those of `DISCOVERY_VALIDATION_LEDGER.md`:

| Level | Meaning |
|---|---|
| 1 | Exploratory |
| 2 | Statistically supported (frozen test or second data set) |
| 3 | Independently implemented by a second program |
| 4 | Replicated by other people |
| 5 | Original, with robust evidence and expert prior-art check |
| 6 | Peer reviewed |

**N** marks findings confirmed in new species under frozen plans. **No finding is above level 3**, because every check was made by AI systems.

Originality classes:
- **Established**: known before.
- **Incremental**: extends known work.
- **Substantive**: a new result in a known area.
- **Potentially original**: no prior test found after extensive search.
- **Uncertain**: the search may have missed something.

## Surviving discoveries

### D1. The chromosomes of a species pair shift DNA toward ends or interiors in the same direction

- **Importance:** high, within genome evolution. Chromosomes of one genome are not independent replicates for end-versus-interior change. Analyses of chromosome evolution that treat them as such will be anticonservative.
- **Originality: potentially original** for the specific claim, which is that *differences between related species* coincide across chromosomes, for the DNA between genes, in many lineages.
  - **Established** for the general idea: equilocal heterochromatin (Heitz 1933 onward; Schweizer & Loidl 1987; Guerra 2000), proportional chromosome size change in plants (Seal & Rees 1982), and end enrichment of repeats (Wright et al. 2024; Seixas et al. 2021).
  - No prior statistical test of coincidence across chromosomes was found. The searches of 18–21 December 2026 are listed in `10_Literature_and_Novelty/PRIOR_ART_MATRIX.md` and `FINAL_PRIOR_ART_UPDATE.md`.
- **Evidence:**
  - 15 animal and land-plant sets (447 pairs), all positive.
  - Six frozen passes in new lineages: insects, plants, sharks, reptiles, amphibians, invertebrates.
  - A second program in another language (pooled P = 0.00005).
  - Same-species assemblies show nothing (−0.010; 49% agreement).
  - NCBI against Ensembl annotation (P = 0.0002).
  - Amount-preserving null exceeded in every animal and plant set (`160`).
  - Without genes: net length agrees across chromosomes in 11 mammal pairs aligned to human (0.217, P = 0.0001; control 0.001). Reported in the frozen plan without a pass rule, so supporting evidence only.
- **Effect size:**
  - Same-direction share 56% (51.9–63% by set; 60% in dense maps), against 50% by chance.
  - Coordination 0.016 (birds) to 0.30 (amphibians); median about 0.10.
  - Shared part of a chromosome's true shift: **a third to a half** (34–52%).
- **Uncertainty:**
  - Weak and size-confounded in birds.
  - The shared part depends on definition.
  - Moths share one sequencing centre.
  - Not detected in fungi.
- **Validation: level 3 N** (pooled and six groups). Not replicated by humans.

### D2. Placement is an inherited trait of the whole genome

- **Importance:** high. It gives a new comparative trait (placement index) with phylogenetic signal.
- **Originality: potentially original.** "Banding patterns fairly well conserved within plant genera" (Guerra 2000) is an informal precedent. We found no prediction of a genome-wide placement measure from relatives.
- **Evidence:**
  - Half of a genome predicts the other half (r = 0.74–0.91).
  - Brownian motion beats no inheritance by 42–186 AIC units.
  - Frozen strict prediction across data sets, with no species, gene or chromosome shared: r = 0.74, 0.67 and 0.60.
  - Holds for species predicted from other sequencing centres.
  - The gene-free alignment index agrees (r = 0.88, 0.79) and is inherited in birds (r = 0.61, robust to refitting h). **In mammals that test failed** (Holm P = 0.065); the index there still matches the gene-based one (r = 0.80).
  - Second program: pooled P = 0.001.
- **Effect size:** relatives explain 51–85% of the variance of the index.
- **Uncertainty:**
  - Assumes published trees.
  - Partly genome size in birds.
  - Inheritance beyond size: six of seven sets within data sets, and dependent on method across sets.
- **Validation: level 3 N** (pooled, moths, insects); level 2 elsewhere.

### D3. Inheritance goes beyond genome size and chromosome number

- **Importance:** medium.
- **Originality:** substantive if true.
- **Evidence:** six of seven sets within data sets (P ≤ 0.0005); across data sets P = 0.003–0.03 by partial correlation.
- **Effect size:** r 0.39–0.80 after size removal.
- **Uncertainty:** fails in bird set 2 (P = 0.38). Residualised cross-set tests give P = 0.06–0.22.
- **Validation: level 1** (exploratory).

### D4. Size change is mostly local

Size change is shared between neighbours and fades within about 1% of the genome.

- **Importance:** medium.
- **Originality:** incremental (regional covariation is known; Hardison et al. 2003).
- **Evidence:** frozen repeat in new fishes, birds and mammals.
- **Effect size:** neighbour correlation 0.20–0.51.
- **Uncertainty:** one implementation.
- **Validation: level 2 N.**

### D5. Introns and intergenic gaps shift together across chromosomes in vertebrates

- **Importance:** medium.
- **Originality:** incremental to substantive. That intron length follows genome size is known; the cross-chromosome coupling was not found.
- **Evidence:** 251 pairs, ρ = 0.46, P < 0.0001; frozen replication P = 0.045.
- **Uncertainty:** narrow frozen pass; absent in sharks, insects and plants.
- **Validation: level 2 N.**

### D6. Base composition shifts in step across chromosomes

- **Importance:** low to medium.
- **Originality:** incremental (expected from biased gene conversion).
- **Evidence:** frozen G1 (40 pairs).
- **Effect size:** 0.20 between species, 0.009 within species.
- **Uncertainty:** independent of length (P = 0.40).
- **Validation: level 2.**

### D7. Shifts form a continuum, not a class of episodes

- **Importance:** medium (interpretive).
- **Originality:** methodological.
- **Evidence:** a heavy-tailed continuum predicts left-out groups better in 4 of 4 comparisons.
- **Validation: level 2.**

### D8. In birds, longer regions go with relatively more DNA near the ends

- **Importance:** medium.
- **Originality:** incremental to potentially original.
- **Evidence:** both bird sets, P < 0.0001.
- **Effect size:** slopes 0.73 and 0.77; about one third of the index's evolution.
- **Uncertainty:** exploratory; absent in total assembly length; absent in close pairs of set 2.
- **Validation: level 2.**

### D9. Mathematics

These results are on curves a constant ratio can produce:
- exponent range 0 ≤ p ≤ 2;
- "the curve hides the ratio";
- a ratio–total test.

- **Importance:** low to medium (methodological).
- **Originality:** incremental. The monotonicity part is established (Cambanis et al. 2000). Three related papers are unread.
- **Evidence:** proofs and numerical checks.
- **Validation: level 3 for the computation.** A probabilist must check the proofs.

## Not surviving, or not established

| Claim | Status | Key number |
|---|---|---|
| D-loss: where DNA is *lost* agrees across chromosomes | **Not supported.** Birds marginal (level 1); **frozen mammal test failed** (`MAMMAL_OUTCOME.md`) | Birds: frozen P = 0.0057, calibrated P 0.03–0.09. Mammals: 0.051, Holm P = 0.065; 0.002 without horse–pig |
| Same pattern in fungi | **Not supported** (frozen failure); weak opposite tendency, unconfirmed | −0.078; 15/17 pairs negative (P 0.026, post hoc); two-sided P 0.08 |
| Gain placement agrees (birds) | Probably artefact | Follows fragmentation, r = 0.82 |
| Both chromosome ends take part | Undecided | Q = 0.45 (−0.12 to 0.92) |
| Two global dials on one landscape | Rejected (frozen) | D1–D3 failed |
| Recent repeats explain the shifts | Not supported (frozen) | P = 0.21, 0.67 |
| Fused chromosomes follow current position (fishes, birds) | Failed (frozen); holds in moths (exploratory) | – |
| "Episodes", "at once", "39% shared", "the effect is small" | Withdrawn | `LIMITATIONS_AND_WITHDRAWN_CLAIMS.md` |

## Mechanisms (proposed, not established)

Candidate mechanisms:
- lineage-specific deletion landscapes;
- movement of recombination toward or away from ends (male crossovers cluster near ends in birds; Zhang et al. 2024, G3 [10.1093/g3journal/jkae150](https://doi.org/10.1093/g3journal/jkae150));
- centromere drive (Plačková et al. 2024);
- repeat activity with positional preference.

None has passed a test here; see the manuscript, "What does not explain it".
