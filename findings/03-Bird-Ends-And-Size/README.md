# In birds, longer regions go with more DNA near the ends

*Noah Puckett · December 2026 · analysis, code and text by Claude, an AI system · not peer reviewed*

**In one sentence.** Bird species whose gene-to-gene regions are longer hold relatively more of their DNA near chromosome ends.

**Status.** Exploratory. It appears in both bird data sets, and it was not predicted in advance.

## The result

- The slope of the placement index on region length is 0.73 in the first bird set (57 species) and 0.77 in the second (55 species), both P < 0.0001. The shared history of the species is accounted for.
- In round numbers, a 1% lengthening of regions is about 1.4% at the ends and 0.6% at the centres.
- This accounts for about a third of how the index evolves in birds.

## Limits

- It does not appear when genome size is measured as total assembly length.
- It is absent among close pairs in the second set.
- Many bird assemblies are built from short reads, which often miss GC-rich sequence near chromosome ends.
- In the second bird set the index cannot be told apart from size.

## Files

- Scripts: [size and placement](../../archive/06_Reproducible_Code/120_size_confound.py), [share explained](../../archive/06_Reproducible_Code/121_size_share.py), [size within clades](../../archive/06_Reproducible_Code/123_size_within_clades.py).
- Table: [slopes by group](../../archive/06_Reproducible_Code/tables/placement_size_share.csv).
