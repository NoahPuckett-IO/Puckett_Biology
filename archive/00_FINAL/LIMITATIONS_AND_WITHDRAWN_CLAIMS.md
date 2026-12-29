# Limitations, failed predictions and withdrawn claims

The complete, dated record is in `CLAIMS_LEDGER.md` (every claim and what happened to it). Frozen plans and their outcomes, including every failure, are in `08_Independent_Validation`. This document is the consolidated summary.

## 1. Limitations of the surviving findings

**Who did the work**
- All analyses, code and text were produced by one AI system (Claude). No human has re-run or checked them.
- The "second implementation" was written by the same AI.
- The third audit was by another AI (ChatGPT), using this archive's tables.
- Frozen plans were hashed on this machine, not in a public registry.
- **No finding is above level 3** on the six-level ledger.

**What is measured**
- Placement is measured from the lengths of regions between conserved single-copy genes that remain neighbours in both species.
- Regions broken by rearrangement cannot be followed. That excludes much of each genome, especially in fungi.
- Net change is observed; gain and loss are separated only in the bird alignments, where the separation is marginal.

**Assemblies and batches**
- Two assemblies of one species share no shift (12 pairs, dense maps; 49% sign agreement).
- Older assemblies carry a little shared error (0.046). In birds and the first mammal set, the shared signal between close relatives is no larger than that.
- Moth genomes come almost all from one sequencing centre, so a centre effect cannot be excluded there.
- Annotation software was not varied systematically, though NCBI and Ensembl annotations agree.

**How much is shared**
- The "shared part" of a chromosome's shift has no model-free single value. It is a third to a half, depending on whether local clusters of change count as chromosome-specific.

**Inheritance**
- Inheritance tests assume the published trees.
- "Gradual change" (Brownian motion) is a description, not a claim about tempo. Comparisons of living species cannot show when a shift arose or whether chromosomes changed at the same time.

**Genome size**
- In birds a third of the evolution of the index goes with longer regions.
- In bird set 2 the index cannot be told apart from size.
- Across data sets, inheritance "beyond size" depends on how size is removed.

**Generality**
- The pattern is seen in all 15 animal and land-plant sets tested (six under frozen plans). Effect sizes vary tenfold.
- In fungi the frozen test failed. The value is slightly negative (−0.078). Fifteen of 17 pairs are negative, against 10.9 expected (P 0.026, post hoc). Two-sided P is 0.08 against both the sign-flip and the pipeline-calibrated null.
- Fungal shifts are barely above noise: 8.8% of chromosomes have |t| > 2, against 8–48% in the animal and plant sets.
- So fungi show at most a weak, unconfirmed tendency in the opposite direction. **The trait is not shown in fungi.**
- Most other eukaryotic lineages are untested (`08_Independent_Validation/COVERAGE_MATRIX.md`).

**Cause**
- No mechanism is established. Tested and not supported:
  - recent repeats (frozen R1–R3);
  - recombination as a common cause of GC and length (G2);
  - two global rates on one landscape (frozen D1–D3);
  - recombination via chromosome length;
  - selection via body mass.

**Loss**
- The DNA-loss version rests on 26 bird pairs aligned to one reference genome.
- It passed its frozen test (P = 0.0057), but against a calibrated null that allows for a rate difference it is marginal (P 0.03–0.09).
- It sits at one end of the chicken chromosomes and is carried by few pairs.
- **The frozen mammal test failed** (Holm P = 0.065). Horse–pig supplies 96% of its signal; 0.002 without it.
- Loss is therefore not supported. With 11 pairs, a weak effect is not excluded.

**Two ends**
- Whether both chromosome ends take part was not settled by the frozen test (Q = 0.45, −0.12 to 0.92).
- Dense maps and moths favour both ends; sparse maps favour one.

**Literature**
- The prior-art search was extensive but finite.
- Some supplements and theses could not be read.
- Seixas et al. 2021 figure 69 was read only through the authors' script.

## 2. Failed frozen predictions

| Plan | Failed | What it means |
|---|---|---|
| Fusions in fishes and birds | F1, F2 | The moth fusion result does not generalise |
| Repeats | R1, R2, R3 | Recent repeats do not explain which ends grew (power 36–74%) |
| Base composition | G2 | Recombination as common driver not supported |
| Two ends | T3 | Did not decide |
| Fungi | U1, U2, U4 | No support in fungi |
| Bird alignments | Net-length control | Net results not interpretable (mouse control degenerate) |
| Mammal alignments | M1, M2a, M4 (and M2b, M2c, M6) | No support for loss as the shared component; gene-free inheritance not shown in mammals |
| Two dials | D1, D2, D3 | Simple gain/loss-rate theory rejected |
| Plants | P4 | Shifts toward the middle do not go with growth |

## 3. Withdrawn or downgraded claims (most important first)

1. **"Where DNA is lost agrees across chromosomes (birds), P = 0.0057"**: downgraded to marginal. A pure loss-rate difference, through a pseudocount, makes the statistic non-zero under the null. Calibrated null P 0.03–0.09. The mammal test then failed, so **loss is no longer proposed as the shared component**.
2. **"The bird loss result survives removing contiguity (0.067)"**: number withdrawn. The adjustment inflates the statistic for any covariate. Calibrated, contiguity explains no more than random covariates.
3. **"Rat unknown bases explain the failed control"**: withdrawn. Mouse drives it; its windows are almost all zero.
4. **"No earlier work had the idea of one placement for a genome"**: withdrawn. Equilocal heterochromatin (Heitz 1933 onward) and plant karyotype "orthoselection" anticipate the general idea.
5. **"Episodes" and "at once"**: withdrawn. A heavy-tailed continuum fits better, and timing cannot be inferred.
6. **"39% is shared"** and **"a constant 41% share"**: superseded by "a third to a half, depending on definition".
7. **"The effect is small (3%)"**: superseded. That figure counted noise.
8. **"Growth explains none of it"**: withdrawn for birds.
9. **"Both ends take part"**: not settled.
10. **Monotonicity of the conditional-variance curve as our result**: withdrawn. Proved by Cambanis, Fotopoulos & He (2000).
11. **First-study claims** (scaling laws, set points in vertebrates, fish compensation, regulated chromosome size): failed or superseded (`CLAIMS_LEDGER.md`).
12. **The frozen mammal bootstrap (`151`)**: defect found by the third audit. It is corrected by a hashed addendum written before any mammal data; `151` is unchanged and still reported.

## 4. Statistical problems found and how they were resolved

| Problem | Found by | Resolution |
|---|---|---|
| Noise variance under-estimated in the shared-part model | First external audit | Model-free estimators; range reported |
| Pseudocount and rate difference imitate coordination of loss | Third audit (partly); my calibrated null (fully) | Calibrated nulls; bird loss downgraded |
| Per-pair covariate adjustment inflates the statistic | Self (`157`, `158`) | Calibrated adjustment; old number withdrawn |
| Bootstrap collapses repeated pairs (`151`) | Third audit; confirmed | Addendum A1 |
| M4 permutation reuses fitted tree weight | Third audit | Refit per permutation: bird W4 unchanged (P 0.001) |
| Could an amount effect produce **gene-based** coordination the same way? | Final adversarial review (`160`) | Amount-preserving null: see `FINAL_ADVERSARIAL_REVIEW.md` |
| Wrong null in G2 | Self | Redone; failed |
| One species mix-up (scripts 80, 89) | Self | Rerun correctly in 92 |
