# Objections: resolved, narrowed, still open

Updated 20 December 2026. Numbers come from the scripts named.

## Resolved

| Objection | What we did | Outcome |
|---|---|---|
| **Shared assembly error.** An error tied to chromosome ends could shift all chromosomes together | Compared 12 pairs of independent assemblies of one species (8 pairs of mouse strains, plus pig, cattle, duck and dog), with the same maps and method as between species (`91`) | **No shared shift at any scale** (−0.012 to 0.020, all P > 0.13), against 0.157 between species |
| **Annotation.** A pipeline could place genes differently near ends | Measured one chromosome from NCBI and the others from Ensembl (`80`, corrected in `92`) | Still 0.10 (0.03–0.18), P = 0.0002, in 20 pairs. Same assembly with two annotations: 0.009, P = 0.12 |
| **Region length is not fully removed.** Matching by length erased the effect in three sets | Found the fault: chromosomes whose genes all lie near one place gave wild slopes. Weighted each slope by its precision, and removed length in three ways (`85`) | All 11 groups show the effect, whichever way length is removed |
| **One pair or a few pairs carry it** | Dropped each pair, then the top tenth of pairs (`96`) | Holds in 9 of 11 groups. See "narrowed" for the other two |
| **Too many tests** | Corrected over 11 groups, and over all 44 versions of this test | All 11 pass the first. Nine pass the second; bird set 2 (0.14) and amphibians (0.06) do not |

## Narrowed

1. **Old assemblies do carry shared error.** In 20 species with two *different* assemblies in NCBI and Ensembl, shifts coincide slightly (0.046, P = 0.002). Pairs with tiny shifts could be affected, above all **birds and the first mammal set**. In those sets the shared variance is no larger than this error, which we could measure only in fishes and mammals. We no longer claim a finding there from these data alone. Mammals do show it in full Ensembl maps (0.085, P = 0.0003).
2. **Amphibians.** The first test rested on one newt pair: without it, 0.074, P = 0.07. Four new pairs from other species passed a frozen test (0.296, P = 0.0001). The claim no longer rests on one pair, but both sets are small.
3. **Bird set 2** loses significance when its top tenth of pairs is dropped (P = 0.10).
4. **Is it important?** Corrected for noise, 39% (32–46%) of a chromosome's shift is shared by its genome. For single regions the shared part stays small, about 3% of change.
5. **Why are birds and mammals weak?** Their regions change little at all, and large shifts are rare: none in 55 bird pairs, six in 67 mammal pairs. Over the whole tree, where differences are larger, the index is as reliable there as elsewhere (0.75–0.81).

## Added in the sixth round

| Objection | What we did | Outcome |
|---|---|---|
| **The index is only genome size in disguise** | Removed size, chromosome number and contig length; predicted each species from others, across different chromosomes (`124`) | Inheritance stays in six of seven sets. **Nothing is left in bird set 2.** Across data sets (`120`) it falls to 0.35, 0.27 and 0.37, clear only in mammals. **Narrowed, not resolved** |
| **Only neighbouring DNA is inherited** | Frozen test with different chromosomes for predictor and target (`119`) | Passed. **Resolved** |
| **The shared fraction rests on assumed noise** (external audit) | Estimated the noise; removed the noise model; dense maps (`130`, `134`, `136`) | Noise was under-stated. Share is a third to a half by definition. **Narrowed** |
| **A common technical bias raises sign agreement** (external audit) | Same-species dense maps (`134`) | 49% against 60% between species. **Resolved where testable** |
| **Annotation causes it** | Bird alignments, no genes (`132`) | Loss placement agrees; index agrees with gene-based index (0.88, 0.79). **Resolved for birds**, but the net control failed and gain follows fragmentation |
| **It is the centromere, not the ends** | Frozen test of the two halves of each chromosome (`110`) | **Open** |
| **"Episodes" is a story** | Compared two classes with a continuum on left-out groups (`116`) | Objection upheld; claim withdrawn |
| **One program, one bug** | Second program in another language | Both main claims hold pooled. Birds, mammals, reptiles and plants not confirmed alone. **Narrowed** |
| **Batches.** Related genomes often come from one project | Controlled contig length and year. Predicted each species only from genomes submitted by other centres (`126`) | Holds in all six vertebrate sets (r = 0.47–0.69). **Resolved for vertebrates, open for moths** (87% from one centre) |
| **Species are not independent** | Tree-based nulls; independent pairs | Over independent pairs, half-genome agreement is lower (0.27 to 0.85) than over species |

## Still open

1. **The cause.** We tested two. *Recombination*, through its footprint in base composition: no link (P = 0.40). *Mobile elements*, through repeats at ends and middles: a frozen test failed, with limited power. Deletion bias, very old or unrecognised repeats, and chromatin remain.
2. **One end or two?** Our frozen test did not decide. Sparse maps lean to one end, dense maps and moths to both.
3. **Why did the fusion test fail in vertebrates?** It had little power: about 20 regions per chromosome, against 159 in moths.
4. **Why is the moth response above 1?** Fused chromosomes respond 1.9 times as strongly as expected, placebo cuts 1.3 times.
5. **Relative or absolute position?** They predict equally well (`103`). This matters for why chromosome proportions are conserved.
6. **Plants.** 44 of 74 pairs were lost to the quality rules, so the survivors are not a random sample.
7. **Regulation.** Net compensation of 10–20% cannot be excluded anywhere, and up to 30% not in the first fish set.
8. **The set point in Lepidoptera** rests on one tree and one dataset.
9. **Effective sample size.** Pairs share no branch if the trees are right. For groups without a tree we rely on NCBI taxonomy. A wrong taxonomy could make some pairs overlap.
10. **Unread papers** on the mathematics: Fotopoulos & He 1999 and 2001, and Bryc 1988. The Seixas 2021 supplement could not be opened.

## Errors of our own found in the fifth round

- **Two species mistaken for one.** Ensembl's short name `svulgaris` is the red squirrel. We had matched it to the starling and compared the two as "one species". Nine short names were ambiguous. All affected tests were rerun (`species_keys.py`, `92`). No verdict changed. One number did: an apparent rise of the shared share with region length went away.
- **A frozen test with the wrong null.** G2 (size against base composition) passed as written. It flipped chromosomes where it should have flipped species pairs. Done properly it fails (P = 0.40). The same correction was applied to our gene-length result, which survived it in vertebrates, and not in insects.
- **"Constant share".** We first read the data as a fixed 41% share. That average comes from a few large episodes and many near-zero pairs.

## Errors found in the sixth round

- **A null that was too narrow.** In script 124 each random split got its own permutations, which averaged the null away. The 95% point rose from about 0.03 to 0.2 once fixed, and one verdict changed (bird set 2).
- **A design flaw in a frozen plan.** Cross-set test X used other genes in the same DNA. Test Y replaced it.
- **A word.** "Episodes" and "at once" claimed more than the data can show.

## Open after the seventh round
11. **Fragmented assemblies.** In birds, differences in assembly fragmentation themselves vary with position in a way shared across chromosomes, and the gain shift follows them. Long-read assemblies of the same birds are needed.
12. **Why the net-length control failed** in three same-species mammal pairs aligned to human. *Ninth round:* the earlier guess (the rat pair's unknown bases) is withdrawn. Pair by pair, mouse Mm10/Mm39 gives 0.425 (P 0.025), dog 0.079 (P 0.18) and rat −0.087 (P 0.73). Mouse's median absolute net per window is exactly 0, so its normalised shifts rest on a few windows (`153`). Explained as a degenerate scale; the control stays failed and net results stay uninterpreted.
13. **Is the bird loss result more than a rate difference?** A constant difference in loss rate, through the 500-base pseudocount and position-dependent totals, produces coordination on its own (0.099 with no noise). Against a calibrated permutation null, W2 gives P 0.033–0.073, and 0.088 without the pseudocount (`155`). Open; the mammal addendum makes this null a gate.
14. **The fungal exception.** −0.078, bootstrap 95% −0.125 to −0.024. Not explained (`COVERAGE_MATRIX.md`).
13. **What moves the loss landscape?** Recombination is the candidate. Not tested in these birds.
14. **GC of alignment windows** was promised by the plan for this case and not done.
