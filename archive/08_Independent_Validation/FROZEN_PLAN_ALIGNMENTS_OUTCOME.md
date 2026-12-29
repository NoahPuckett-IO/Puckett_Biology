# Outcome: placement in birds from whole-genome alignments

Opened 20 December 2026, about 21:00 UTC, after all downloads had finished. The hashes of the plan and of scripts 131, 132, 124_core and 50_shift were verified first. Nothing was changed. Requirement met: 26 usable bird pairs, against a minimum of 15. Each pair has 16 chromosomes, a median of 80 windows, and 98.4% of chicken bases covered by both species.

## Controls first
The plan: two assemblies of one species must give no P < 0.05.

| Control (3 pairs: dog, mouse, rat) | Agreement | P | Verdict |
|---|---|---|---|
| Net length | 0.137 (−0.087 to 0.425) | **0.039** | **Failed** |
| Loss | −0.058 | 0.81 | Passed |
| Gain | 0.013 | 0.35 | Passed |

**So the net-length result cannot be separated from assembly artefacts by this test.** The loss and gain results can, within the limits below.

## Frozen tests (Holm correction over W1–W4)
| | Prediction | Result | Corrected P | Verdict |
|---|---|---|---|---|
| W1 | Net length agrees across chromosomes | 0.083 (0.025–0.152), P = 0.0002 | 0.0008 | Passed as written; **control failed** |
| W2 | Placement of **loss** agrees across chromosomes | 0.049 (0.009–0.095), P = 0.0057 | 0.0057 | **Passed** |
| W3 | Placement of **gain** agrees across chromosomes | 0.055 (0.010–0.107), P = 0.0013 | 0.0026 | **Passed** |
| W4 | Index inherited across chromosomes, 52 species | r = 0.61 (null 95%: 0.24), P = 0.0005 | 0.0015 | **Passed** |
| W5 | Same, size removed (no prediction) | r = 0.23 (null 95%: 0.15), P = 0.011 | – | Reported |

Reported without prediction: the net shift on one half of the chromosomes predicts the other half (0.44, P = 0.011). Loss on one half predicts *lower* net on the other (−0.32, P = 0.017), and gain predicts higher net (0.38, P = 0.002), as they should.

## What the plan said each outcome would mean
- **W1 passes:** "the claim holds in birds by a second method". It passed, but the net control failed, so this reading is weakened. W2 and W4 carry the conclusion instead.
- **W2 and W3 both pass:** "both differ; neither alone is the mechanism".
- **W4 passes:** inheritance holds in birds in a measure with no genes.

## Checks made afterwards (exploratory, `140`, `141`; the plan required the contiguity check)
| Check | Result |
|---|---|
| Do differences in assembly **fragmentation** themselves vary with position in a way shared across chromosomes? | **Yes** (0.10, P = 0.0001). A pathway for artefact exists |
| Pair's mean **gain** shift against its fragmentation shift | **r = 0.82, P = 0.0005.** The gain result is probably largely an artefact of fragmented assemblies |
| Pair's mean **loss** shift against it | r = −0.50, P = 0.15. Not significant |
| Agreement after regressing both contiguity measures out, pair by pair | Loss 0.067 (P = 0.0001); gain 0.066 (0.0004); net 0.092 (0.0001) |
| Same-species controls | Modern assemblies, hardly fragmented (mean difference 0.01–0.03, against 1.34 in bird pairs). **They cannot vouch for fragmentation in the short-read bird genomes** |
| Why the net control failed | The rat pair differs greatly in unknown bases (Rn6 against Rn7). Not settled |
| W4 in the 26 species never used before | r = 0.64, P = 0.002 |
| W5 in those 26 | r = −0.33, P = 0.46: **nothing beyond size** |
| Alignment index against gene-based index, same species | **r = 0.88** (13 species, P = 0.0001) and **0.79** (12, P = 0.0014) |
| GC of windows | Not fetched. Not done, though the plan said it would be |

## Conclusion
1. **The placement of DNA *loss* differs between sister bird lineages, with a weak tendency for chromosomes to go the same way** (wording corrected after a second audit: 52% of chromosome pairs agree in direction; no pair agrees on all 16). This passed a frozen test with a clean control and survives correction for contiguity. It is the first test here that separates loss from gain, and it supports the hypothesis that an inherited difference in where DNA is lost underlies placement. Its effect is small (0.05).
2. **The gain result is not trustworthy**: it follows assembly fragmentation.
3. **Placement is inherited in birds** in a measure without genes, also in species never used before. It agrees closely with the gene-based index of the same species.
4. **Beyond size, birds show little or nothing** (0.23 overall, none in new species). This matches bird set 2 from genes.
5. Limits: alignments to chicken only; mostly short-read genomes from few projects, so shared batch effects cannot be excluded; one AI; no outside replication.

## Addendum, later on 20 December 2026 (exploratory; nothing above changed except two corrected phrases)
After a second audit, the loss result was attacked further (`09_Statistical_Audits/RESPONSE_TO_SECOND_AUDIT.md`). It survives changes of pseudocount, coverage, null and reference proximity. It **disappears when the two end windows are removed**, and among single windows only the high-coordinate end carries it. Three pairs carry much of it, as a heavy-tailed continuum predicts. The bird placement index from alignments loses its agreement with the gene-based index once end windows are removed (r = −0.22 and 0.10). So in birds both the loss result and the index rest on the outermost megabases. Whether that is biology at GC-rich, recombination-rich chromosome ends or missing sequence in short-read assemblies is **not decided**.
