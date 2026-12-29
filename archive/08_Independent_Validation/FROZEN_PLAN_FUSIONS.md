# Frozen plan: do fused vertebrate chromosomes follow current or ancestral position?

Written 20 December 2026, after the Lepidoptera result (`54_fused_ends.py`, exploratory) and before any estimate in fishes or birds. Only counts and expected standard errors were printed (`55_fused_vertebrates.py design`).

**Idea.** When chromosomes fuse, former ends become interior. If the shared end-versus-middle shift is tied to *place*, regions follow where they are now. If it is tied to *inherited sequence*, they follow where they were.

**Data.** Both fish and both bird datasets pooled. Their unfused chromosomes were analysed before, but the fused ones were never examined in this way. This is a new test on partly used data, not a new sample.

**Method.** Exactly `55_fused_vertebrates.py open`. Ancestral blocks: chromosomes of *Plectropomus leopardus* (24 chromosomes, most genes) and chicken. A species pair's shift is measured only on unfused chromosomes. 84 fused units in fishes, 26 in birds.

| | Prediction | Passes if |
|---|---|---|
| F1 | Pooled response by current position is positive | one-sided p < 0.05 by sign flips |
| F2 | Pooled response by ancestral position is smaller than by current position | difference > 0 and the ancestral 95% interval includes 0 |

**Design.** Expected standard error 0.20 (current) and 0.17 (ancestral). A response of 1 would be found almost always; one of 0.5 about 80% of the time. The reliability of the shift is only about 0.5, and some blocks may be splits in the reference species, which would blur both positions.
