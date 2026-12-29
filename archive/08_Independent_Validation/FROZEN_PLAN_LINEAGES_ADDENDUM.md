# Addendum to FROZEN_PLAN_LINEAGES.md, written before any new-lineage result was computed

20 December 2026, 15:09 UTC. The download was still running; only file sizes and record counts had been seen.

**L5 has a flaw.** It asks whether the gene-length shift goes with the gap shift on other chromosomes, and its null flips the sign of single chromosomes. When both shifts are shared inside a species pair, that null is too narrow (see `FROZEN_PLAN_GC_OUTCOME.md`). L5 will be run and reported as frozen. **The pair-level test in `98_pair_level.py` (signs flipped for whole pairs, two-sided P < 0.05) decides what we conclude.**

L1 to L4 and L6 are not affected: they ask whether chromosomes are independent, and flipping chromosomes is the right null for that.
