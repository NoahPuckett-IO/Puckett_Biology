# Frozen plan: placement in birds, from whole-genome alignments

Frozen 20 December 2026, 19:39 UTC. When this was written, the download had just started: one control assembly (dog on human) was on disk, and no bird. From earlier probing we had seen row counts, gap sizes and shared gaps in ONE window (chicken chr2, 50–51 Mb) for five birds. That window is not used. No difference between positions had been computed for any species.

## Why this test
- **Birds are our weakest group.** The second program did not confirm them, and in set 2 the index could not be told from size. A fair new test should go where the claim is most likely to fail.
- **It is independent in data, method and maker.** Alignment nets were made by UCSC, mostly from short-read genomes of the bird phylogeny projects. No gene annotation is used. Half of the 52 species have never been used here.
- **It separates losses from gains.** We have never been able to do that. Where chicken and a sister species share a stretch that a species lacks, the species lost it.

## Data
52 birds aligned to chicken (galGal6): 16 chromosomes of at least 13 Mb, five 1-Mb windows each (both ends, the centre, halfway between). Ends start 0.5 Mb in. Controls: two assemblies of one species aligned to human, three pairs (dog, mouse, rat), 12 chromosomes.
Pairs of birds: closest relatives first on the tree of Claramunt et al. 2025, sharing no branch. Four tips missing from the tree are replaced by a close relative (list in the script).

## Tests (scripts `131`, `132`, `124_core`)
Shift of a chromosome: slope of a quantity on closeness to the end, at least 4 windows, clipped at 3 robust SD within the pair. Chromosomes agree if products of shifts of different chromosomes are positive on average; null: random signs per chromosome.

| | Prediction | Passes if |
|---|---|---|
| **W1** | Net length: chromosomes of a bird pair agree | one-sided P < 0.05 |
| **W2** | Losses: the difference in loss *rate* between two sisters varies with position in the same direction on all chromosomes | one-sided P < 0.05 |
| **W3** | Gains: the same | one-sided P < 0.05 |
| **W4** | The index of a species is predicted by its relatives across different chromosomes | P < 0.05, species permuted over the tree |
| W5 | W4 after removal of size | reported; it failed in bird set 2 and held in set 1, so we make no prediction |
| Control | Two assemblies of one species do not agree (net, loss, gain) | no P < 0.05 |

W1–W4 are corrected by Holm. W2 and W3 use rates: a lineage that loses more DNA everywhere, on a fixed landscape, gives **no** shift. So W2 or W3 can pass only if the *placement* of loss or gain differs between lineages.

Also reported, without prediction: whether the shift in loss, or in gain, on one half of the chromosomes predicts the net shift on the other half.

## What each outcome will mean
- **W1 and W4 fail:** birds are removed from the claim.
- **W1 passes:** the claim holds in birds by a second method.
- **W2 passes, W3 fails** (or the reverse): the inherited part lies in where DNA is lost (or gained).
- **Both pass:** both differ; neither alone is the mechanism.
- **Both fail, W1 passes:** the source is in events this test cannot see (over 5 kb, repeats in tandem, unassembled).

A result counts only with at least 15 usable bird pairs.

## Known weaknesses
- Short-read genomes miss long repeats. Gains over a few kb are under-counted. Losses are safer.
- Poor assembly near GC-rich ends could differ between species and look like a shared shift. The loss test leaves out gaps with unknown bases or tandem repeats, but cannot exclude this. If W2 passes, the shift will be compared with assembly contiguity and GC afterwards.
- Positions are those in chicken. Bird chromosomes are conserved, but not perfectly.
