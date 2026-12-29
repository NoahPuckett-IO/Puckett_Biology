# Outcome of FROZEN_PLAN_TWO_ENDS.md

Opened 20 December 2026. 238 pairs, 3,166 chromosomes, pooled without Lepidoptera, as planned.

| | Result | Verdict |
|---|---|---|
| T1, halves of different chromosomes agree | 0.063 (0.048–0.081), P = 0.0001 | **Passed** |
| T2, the two halves of one chromosome agree | 0.029 (−0.006 to 0.064), P = 0.042 | **Passed narrowly** |
| T3, both-ends model | Q = 0.45 (−0.12 to 0.92): includes 0, excludes 1 | **Failed** |

T3 was the test that mattered. In these sparse maps the data lean toward a change at one end.

**Afterwards (exploratory).** Simulations gave Q = 1.00 when both ends changed and 0.01 when one did, so the measure works. In dense Ensembl maps (37 pairs) the two ends agree: P = 0.001, Q = 1.17 (0.43–2.16). In moths Q = 1.97 (1.56–2.54). In plants the gene-poor end carries more of the shift (0.29 against 0.11, P = 0.0004). In vertebrates the two kinds of end do not differ (P = 0.70).

**Reading.** Not settled. A pure one-end model fails in dense maps and in moths. A pure both-ends model fails in sparse maps. Mapped centromeres would decide.
