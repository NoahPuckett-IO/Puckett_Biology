# Pre-analysis plan (frozen before any global chromosome-length data were analysed)

Written 18 December 2026, 15:5x UTC, while the NCBI download was still running. This is an internal,
time-stamped plan, not a registration with a third party. Its SHA-256 is printed in the run log.

## What had already been seen (exploratory / discovery data)
Only the published Lepidoptera data of Wright et al. 2024 (GitHub copy): intact Merian-element lengths,
BUSCO positions, repeat densities and phylogeny. In 89 phylogenetically independent species pairs:
* 95% of the summed variance of log-length change of homologous autosomes was shared by all chromosomes;
* chromosome elasticities were close to 1 and did not track repeat density (the "source" prediction, slope 1, failed);
* variance of local expansion fell with window size roughly as a power law with exponent near -0.5.
No length from the global data set had been plotted, summarised or tested. (Record titles of ~240 random
sequences, with their lengths, had been printed once to write the parser.)

## Data split
Species from the global NCBI set are split by taxonomic FAMILY: family goes to the *exploration* half if
int(md5(family name), 16) is even, else to the *confirmation* half. Code is developed on the exploration half.
Confirmation results are computed once with the final code; any later change is listed as a deviation.

## Inclusion
Reference assembly, chromosome level or complete; chromosomes = records naming a chromosome or linkage group,
not organelle, unplaced or unlocalised; sex chromosomes (X, Y, Z, W, numbered or not) and B chromosomes removed;
n >= 5 autosomes; placed fraction (chromosomes / total assembly length) >= 0.90; contig N50 >= 100 kb.

## Pairs
Species in the same genus (secondary: same family, different genera) with the SAME number of autosomes.
Each species is used at most once per pairing; 200 random pairings are averaged.

## Quantities
For a pair, z_i = ln(L_iB / L_iA) over matched chromosomes; U = mean(z); s2 = var(z).
* Shared fraction  C = mean(U^2 - s2/n) / [mean(U^2 - s2/n) + mean(s2)]
* Excess over independent chromosomes  Psi = mean(U^2) / mean(s2/n)      (null: 1)
* Spread exponent  theta: slope through the origin of ln(sd_B/sd_A) on ln(gm_B/gm_A), sd = SD of ln length,
  gm = geometric mean length   (proportional 0; equal increments -1)
Chromosomes are matched by size rank where homology is unknown. Rank matching can only shrink s2, so it
biases C and Psi upward; the bias is measured where true homology is known and by simulation, and corrected.

## Confirmatory hypotheses (confirmation half and independent vertebrate homology data)
H1  Psi > 10 and C > 0.5 in every major group with >= 15 pairs (Lepidoptera, other insects, vertebrates, plants).
    Refuted in a group if the 95% CI of C lies below 0.5.
H2  theta is closer to 0 than to -1: 95% CI inside (-0.5, 0.5) in every major group. Equal increments refuted if CI excludes -1.
H3  Homology-resolved vertebrates (genes shared by symbol): C > 0.5, Psi > 10 without any rank matching.
H4  Vertebrate local-expansion variance falls with window size with an exponent shallower than -1 (the value for
    independent local events) between 0.2 and 5 Mb, and the genome-wide term exceeds the extrapolated curve.
H5  Sex chromosomes have larger chromosome-specific change than autosomes of the same species pair.

## Outcomes that would overturn the main claim
* C falls to < 0.5 after bias correction, or is driven by assembly quality (pairs matched for submitter and N50 differ).
* Genome-size differences are technical: assembly ratio uncorrelated with independent estimates.
* The result disappears when pairs with different assembly methods are removed.

---
# Addendum 1 (written after the exploration half and the vertebrate homology data, BEFORE the confirmation half)

Deviations: the bias correction was replaced by a version checked on Lepidoptera with known homology (it overstates
specific variance about 1.5-fold, so it understates C). Intervals are cluster bootstraps over genera, or families.

Already failed or weakened:
* H1 as written (C > 0.5 in every group) FAILED in exploration vertebrates (0.17) and fungi (0.14).
* H3: pooled vertebrates C = 0.70 but its interval [0.45, 0.84] includes 0.5; mammals and birds are below 0.5.
* "Shared variance differs among families far more than specific variance" FAILED (SD of logs 1.41 v 1.32). Dropped.
* Allocation in proportion to repeat content FAILED in Lepidoptera.

New confirmatory hypothesis
H6  In s2 = a + b|U|^p the exponent p is below 2 (specific change is not a fixed fraction of growth).
    Because rank matching biases p down (a true 2 is recovered as about 1.7), the criterion is: upper 95% limit < 1.6
    for all confirmation pairs pooled. Expected p about 0.5-1.
H7  Between-congener |U| exceeds same-species replicate |U| (technical noise) in every group with >= 20 of each.
Confirmation is judged on: H1 (per group, as written), H2, H6, H7.
