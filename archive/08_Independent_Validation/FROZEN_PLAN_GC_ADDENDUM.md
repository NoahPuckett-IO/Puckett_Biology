# Addendum to FROZEN_PLAN_GC.md

20 December 2026, about 15:00 UTC, before any GC value was downloaded. Some Ensembl short names were matched to the wrong species (for example `svulgaris`, the red squirrel, was read as the starling). The species names were corrected (`species_keys.py`) and the pair list was rebuilt by the same rule. The plan uses the corrected list in `tables/spatial_scale_pairs.csv`. Predictions, statistics and thresholds are unchanged.
