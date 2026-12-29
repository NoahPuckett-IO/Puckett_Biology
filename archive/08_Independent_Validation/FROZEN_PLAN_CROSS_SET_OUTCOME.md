# Outcome of FROZEN_PLAN_CROSS_SET.md and FROZEN_PLAN_CROSS_SET_STRICT.md

Opened 20 December 2026.

| Test | Group | r | P | After Holm | Verdict |
|---|---|---|---|---|---|
| X1 | Fishes | 0.82 | 0.0002 | 0.0006 | **Passed** |
| X2 | Birds | 0.77 | 0.0008 | 0.0008 | **Passed** |
| X3 | Mammals | 0.74 | 0.0002 | 0.0006 | **Passed** |
| Y1 (strict) | Fishes | 0.74 | 0.003 | 0.006 | **Passed** |
| Y2 (strict) | Birds | 0.67 | 0.007 | 0.007 | **Passed** |
| Y3 (strict) | Mammals | 0.60 | 0.002 | 0.006 | **Passed** |

**A flaw in the first plan.** The two sets use different genes, but these lie in the same stretches of DNA. Inheritance of single regions could therefore pass X1–X3. We saw this after X had been opened. The strict plan also uses different chromosomes, and it is the one we rely on.

**Control.** With shuffled positions, mean r was −0.07, 0.05 and 0.01 (SD over splits 0.15 to 0.26).

**Added afterwards, against us.** Much of this power is shared with genome size and chromosome number. After both are removed, r falls to 0.35 (P = 0.17), 0.27 (P = 0.10) and 0.37 (P = 0.04). Inside each data set, where there are closer relatives, inheritance survives that removal in six of seven sets (script 124).

**An error caught.** The first version of script 124 drew new permutations for every split. That made the null far too narrow (95% points of about 0.03 instead of 0.2). It was corrected before any result was used, and it changed one verdict: bird set 2 went from P = 0.002 to 0.38.
