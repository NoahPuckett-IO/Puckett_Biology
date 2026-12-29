# Outcome of FROZEN_PLAN_GC.md (opened 20 December 2026, 15:06 UTC)

40 between-species pairs and 12 same-species pairs entered. One pair (goat–sheep) had too few chromosomes with a GC slope.

| | Prediction | Result | Verdict as written |
|---|---|---|---|
| G1 | GC shifts coincide across chromosomes | 0.201 (0.141–0.270), P = 0.0001 | **Passed** |
| G2 | GC shift goes against size shift on other chromosomes | −0.030 (−0.100 to 0.041), P = 0.0002 | **Passed as written, but the test was wrong** |
| G3 | Same-species pairs show no GC coordination | 0.009, P = 0.27 | **Passed** |

**Why G2 does not count.** The frozen null flips the sign of each chromosome. GC shifts are shared inside a pair, and so are size shifts. Their product then varies far more from pair to pair than chromosome flips allow, whether or not the two are linked. Linkage has to be tested across species pairs. Flipping whole pairs gives **P = 0.40**; the rank correlation of pair means is −0.17 (P = 0.33). We saw this after opening the result. The correction goes against us.

**What we conclude.** Base composition also shifts in step across chromosomes. That shift is not measurably tied to the size shift. The data give no support to the idea that one change in recombination drives both. They do not exclude a weak link: the interval reaches −0.10.
