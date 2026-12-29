# Frozen plan: are the episodes made of mobile elements?

Written 20 December 2026, before any repeat of the species in the test was looked at. The row format was checked on zebrafish, which is not in the test.

**Idea.** In a few species pairs, chromosome ends gained or lost much DNA relative to middles, on all chromosomes (`97_episodic.py`). If bursts of mobile elements with a shared preference for ends (or middles) caused this, then the genome whose ends grew should have **more repeats at its chromosome ends, relative to its middles**, than the other genome.

**Pairs.** All fish, mammal, reptile and amphibian pairs of `tables/episodic_pairs_named.csv` with episode probability above 0.8. Both genomes need a RepeatMasker track in the UCSC browser and numbered chromosomes.

**Data.** UCSC `repeatMasker` track. Per genome: the 6 largest numbered chromosomes, and 8 windows of 40 kb on each, centred at 3% and 8% of chromosome length from each end ("ends") and at 40% and 46% from each end ("middles").

**Measure.** F = share of the window covered by interspersed repeats (simple repeats, low complexity, satellites and RNA genes left out). Repeats stretch a region by −ln(1 − F). R = mean of −ln(1 − F) over end windows minus middle windows. ΔR = R in the second genome minus R in the first. The size shift m has the same sign convention. Ends and middles differ by 0.70 in closeness to the end, so 0.70 × m is the expected ΔR if repeats explain the whole shift.

| | Prediction | Passes if |
|---|---|---|
| R1 | ΔR has the same sign as m: positive correlation through the origin over pairs | one-sided P < 0.05, flipping the sign of ΔR for whole pairs |
| R2 | The slope of ΔR on 0.70 × m lies above 0 and is at most 1 | 95% bootstrap interval over pairs excludes 0 |
| R3 | The same as R1 for young repeats only (below 10% divergence from their consensus) | one-sided P < 0.05 |

**What would count against the idea.** R1 near zero. A negative value would mean that the ends which grew did so without repeats.

**Known weaknesses.** Repeat libraries differ in quality between species. Where a library is poor, repeats are missed at ends and middles alike, which shrinks ΔR. Window sampling adds noise. Power was not simulated. A pass shows that repeats take part, not that they are the first cause.
