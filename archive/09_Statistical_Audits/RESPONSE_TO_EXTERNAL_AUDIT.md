# Response to the external audit of 20 December 2026

The audit (`external_audit/`: its README, code and output, unchanged) was made by a second AI from **our own archive**, after it had read our conclusions. It is an additional computational check. It is not a replication: it uses the same species, the same gene positions and the same choice of pairs. It does not raise the level of any claim in the validation ledger.

We reran it, looked for the source of every difference, and tested the objections it raised. **The audit was right on every point of substance. One of our headline numbers has to be restated because of it.**

## 1. Does the audit reproduce? Yes
`audit.py` on the delivered archive gives its published output, identical except beyond the twelfth digit.

## 2. Why do its group estimates differ from ours? Marker choice, not an error
The audit left a gap of up to 7.1 points unexplained. We ran its own functions on four inputs (script `138_audit_isolate.py`, table `audit_isolation.csv`).

| Input to the auditor's code | Largest gap from our shares |
|---|---|
| As published: every single-copy gene shared by the two species | 7.1 points |
| Only genes single-copy in at least 70% of the species of the set, which is our rule | 4.6 points |
| Our gene positions | 1.0 point |
| Our slopes and sampling variances (only the optimiser is theirs) | 0.0 points |

Squamates and amphibians, where we use no such rule, agree from the start. **We found no error in either program.** The spread of 1 to 7 points shows how much the share depends on which genes are used. That belongs in its uncertainty, and our intervals did not include it.

The audit's agreement in sign, 55.9% against 50% expected, becomes 51 to 60% by group with our markers. All eight groups keep P ≤ 0.015.

## 3. Is the 39% sound? Only as one number among several. We restate it
The audit multiplied our sampling variances by 0, 0.5, 1 and 1.5 and saw the share swing widely. It asked for calibration from the data. We did three things.

**a. Estimated the size of the noise.** Our assumed variances were **too small**, by a factor of about 1.3 to 2.5 by likelihood and 1.4 to 4.0 by block jackknife. Neighbouring regions change together, as the audit suspected. With the estimated noise, the model gives *higher* shares: the median over groups goes from 37% to about 75%, and several groups reach 100%. So our number was not inflated by this error. It also was not well determined.

**b. Removed the noise model.** Split each chromosome's regions into two sets and multiply their slopes. Errors of separate regions cancel on average, and no variance has to be assumed (`130`).

| Design | Shared part, 15 groups |
|---|---|
| Alternate regions | 34% (28–41) |
| Alternating blocks of three regions | 38% (31–45) |
| Blocks of five, with a gap | 44% (37–51) |

Leaving out any one group gives 33 to 45%.

**c. Repeated this in dense maps,** with thousands of regions per pair (41 pairs, `134`). The share is 34% for neighbouring regions and rises to 52% (29–77) when the two halves are kept 15 regions apart. The shared variance itself hardly moves (0.198 to 0.208). Only the chromosome-specific part shrinks.

**What we now say.** The *shared* component is robust. The *percentage* depends on what is counted as specific to a chromosome: if local clusters of change count, about a third; if they do not, about half or more. "39%" is the value of one model. We no longer give it as *the* result.

Other choices (`136`): 1,000 bootstrap samples instead of 60 give 38% (32–45). A free mean instead of a fixed zero gives 36% as the median, against 37%. Leaving out the scaling to each pair's regional variance gives 75%, with a very wide spread.

## 4. The fixed zero mean
Accepted. It was not stated. It is the right model here: which species of a pair comes first is arbitrary, so the average shift over pairs is zero by construction. A free mean changes little. The methods now say so.

## 5. Could a common technical bias cause the agreement in sign?
The audit noted that its sign test assumes independent, symmetric signs. In the dense maps we can check this directly.

| | Chromosome pairs with the same sign |
|---|---|
| Different species (41 pairs) | **60.3%** (P < 0.0001) |
| Two assemblies of the same species (12 pairs) | **49.2%** (P = 0.78) |

So a bias that comes from assembly or annotation is not the source in these maps. This control exists only for species with dense maps: mouse, pig, cattle, duck and dog.

## 6. Does the agreement depend on our choices? Not in sign
- **72 analyses** (how length is held constant, how position is measured, clipping, minimum number of regions, size of regions): agreement 54.1 to 57.8%, all P ≤ 0.0001. Between 13 and 15 of 15 groups lie above 50% (`133`).
- **Whole orders as the unit.** Resampling 92 taxonomic orders and counting each once gives 57% (55–60). 61 of 92 orders lie above 50%. Many orders hold one pair, so this is noisy for each.
- **Weak groups.** Birds are lowest: 52.5% and 51.9%. Invertebrates are not significant (P = 0.11).

## 7. Removing size: the audit's way gives a better answer than ours
We had removed size from the index in both data sets *before* predicting. The audit removed it from prediction and outcome *afterwards*, which is an ordinary partial correlation. Its table was the non-strict one. We ran both ways on the same 40 strict splits (`135`).

| Strict test: other species, genes **and** chromosomes | Fishes | Birds | Mammals |
|---|---|---|---|
| Nothing removed | 0.71 (P = 0.003) | 0.70 (0.008) | 0.60 (0.001) |
| Size removed afterwards (audit) | **0.71 (0.003)** | **0.32 (0.033)** | **0.54 (0.003)** |
| Size removed before (ours) | 0.32 (0.22) | 0.28 (0.08) | 0.34 (0.06) |

Our way also throws away every part of the index that happens to run parallel to size on the tree. The truth lies between the two. Both are exploratory, and the choice matters. We report both, and withdraw the sentence that prediction across data sets "leans heavily on size" for fishes and mammals. For birds it stands.

As the audit says, "size" here is the mean length of regions, not genome size.

## 8. Saved for auditing, as asked
`cross_set_strict_splits.csv.gz` (each split, species, predicted and observed), `cross_set_strict_chromosomes.csv` (role of each reference chromosome in each split), `cross_set_strict_regions.csv.gz` (regions with their marker genes and reference chromosome).

## 9. Still open
| Audit's point | State |
|---|---|
| Normal intervals for shares bounded at 0 and 1 | Logit scale gives 40% (34–45). Groups at the boundary remain poorly measured |
| Independence between groups | Assumed. Sets 1 and 2 of one class share ancestors |
| Supplementary figure 69 of Seixas et al. | Not opened. Its content is now known from the authors' own script; see the prior-art matrix |
| External evaluation with independently chosen species and methods | Not possible for us. Closest we could do: a frozen test in 52 birds from whole-genome alignments made by UCSC, without genes, half of the species never used. Loss placement agrees across chromosomes (P = 0.0057, clean control); the net-length control failed; the gain result follows assembly fragmentation. The alignment index of a species agrees with its gene-based index (r = 0.88 and 0.79). See `08_Independent_Validation/FROZEN_PLAN_ALIGNMENTS_OUTCOME.md` |
| Priority | Not established, and weaker than we thought; see the novelty assessment |

## What kind of check is which
| Kind | Have we got it? |
|---|---|
| Same code, same data, other machine folder | Yes |
| Other code, same data | Yes: our JavaScript program, and this audit |
| Same makers, other data and method | Yes, several, including genome alignments |
| Other people, same data | **No** |
| Other people, other data | **No** |
| Peer review | **No** |
