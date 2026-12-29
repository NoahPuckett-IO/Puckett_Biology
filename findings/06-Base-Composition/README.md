# Base composition shifts in step across chromosomes

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** Related species also differ in where GC-rich sequence lies along chromosomes, and those differences agree across chromosomes, but they do not follow the shifts in length.

**Status.** Supported. The agreement test was frozen in advance.

## The result

- Agreement of GC shifts across chromosomes is 0.20 (0.14 to 0.27) over 40 species pairs.
- Between two assemblies of the same species it is 0.009.
- GC shifts and length shifts on different chromosomes are not linked: P = 0.40.

## A test that passed and was then counted as failed

The plan also predicted that recombination drives both GC and length (test G2). It passed as written, with P = 0.0002. We then found that its null distribution was wrong. Done properly it gives P = 0.40, so **G2 is counted as failed**.

## Limits

Agreement in GC is what biased gene conversion would lead one to expect, so this result is an extension of known work.

## Files

- Plan: [GC](../../archive/08_Independent_Validation/FROZEN_PLAN_GC.md), [addendum](../../archive/08_Independent_Validation/FROZEN_PLAN_GC_ADDENDUM.md), [outcome](../../archive/08_Independent_Validation/FROZEN_PLAN_GC_OUTCOME.md).
- Script: [test](../../archive/06_Reproducible_Code/94_gc_test.py). Table: [results](../../archive/06_Reproducible_Code/tables/gc_test.csv).
