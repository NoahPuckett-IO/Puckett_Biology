# Frozen plan: does a footprint of recombination move with the shared size shift?

Written 20 December 2026, before any GC value was downloaded. Region lengths of these species pairs have been analysed already (`91_spatial_scale.py`); GC has not.

**Idea.** Recombination raises GC through biased gene conversion, and goes with DNA loss in birds and mammals (Nam & Ellegren 2012). If lineages differ in how crossovers are spread between chromosome ends and middles, then in a pair of species:

- the change in gene GC from middle to end should be shared across chromosomes, and
- where ends gain GC, ends should shrink: the GC shift of one chromosome should go **against** the size shift of *other* chromosomes.

**Data.** Ensembl 116, percentage GC of every protein-coding gene (introns included), for the between-species pairs and same-species pairs of `91_spatial_scale.py`.

**GC shift.** Per pair and chromosome pair: change in logit gene GC (second species minus first, clipped at the 5th and 95th percentiles), regressed on closeness to the chromosome end, with the change in log gene length and the mean log gene length as covariates. Slope on closeness to the end = GC shift, weighted by precision as in `85_precision.py`. **Size shift:** as in `91`, k = 3.

**Tests.** Signs of whole chromosomes are flipped, the same way for both shifts, 10,000 times.

| | Prediction | Passes if |
|---|---|---|
| G1 | GC shifts coincide across chromosomes | one-sided P < 0.05 |
| G2 | GC shift on one chromosome against size shift on **other** chromosomes is **negative** | one-sided P < 0.05 for a negative value |
| G3 | Same-species pairs show no coordination of GC shifts | P > 0.05 |

**What would count against the idea.** G2 near zero or positive. A positive value would fit repeats that carry high GC, or ends that grow where recombination is high.

**Known weakness.** Gene GC responds slowly, and also reflects the GC of repeats inserted in introns. The covariate for gene length reduces this and does not remove it. A pass would support recombination; it would not prove it.
