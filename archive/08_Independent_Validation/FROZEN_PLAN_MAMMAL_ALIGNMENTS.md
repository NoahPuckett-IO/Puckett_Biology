# Frozen plan: placement of DNA loss in mammals, from whole-genome alignments

Frozen 20 December 2026, 22:51:28 UTC. **No mammal window outside the six same-species control assemblies has been downloaded.** Those six (dog CanFam4/6, mouse Mm10/39, rat Rn6/7, on hg38 chromosomes 1–12) were downloaded for the bird plan as controls. Before freezing, the test script was dry-run on them. That run printed agreement for three *cross-species* comparisons among dog, mouse and rat (0.52 over 3 pairs). **Mouse, rat and dog are therefore excluded from the test pairs** and serve only as controls.

## Why
In birds the placement of DNA loss agreed weakly across chromosomes (frozen W2; 52% of chromosome pairs in the same direction). Afterwards we found that the signal sits in the outermost window at one end, is carried by a few pairs (as a heavy-tailed continuum predicts), and cannot be separated from incomplete short-read assembly of GC-rich chromosome ends. Mammals have many newer assemblies, a different reference (human) and gene-based maps that show a gradient along the whole chromosome. A frozen test there asks whether the loss result is general, and whether it is terminal or a gradient.

## Data (scripts `150_mammal_nets_download.py`, `151_mammal_nets_test.py`, hashes below)
- Species: every hg38 net track whose code is in the fixed table of script 150 and whose species is on the mammal tree of Upham et al. 2019, within 1.25 × the human–mouse tree distance of human. Newest assembly per species. Mouse, rat and dog excluded from tests.
- Pairs: disjoint closest pairs on the tree, at most 18, closest first.
- Controls: dog, mouse and rat old/new assemblies, plus up to 5 further same-species pairs.
- Windows: 1 Mb at 0, 1/4, 1/2, 3/4 and 1 of each of the 22 autosomes (ends start 0.5 Mb in). Two download stages on two different days, each within the UCSC daily allowance. **The test is opened only when both stages are complete.**
- Measures: as in the bird test (`132`): loss, gain and net per window.

## Tests
| | Prediction | Passes if | Expected size |
|---|---|---|---|
| **M1** | Loss shifts agree across chromosomes | coordination > 0, one-sided P < 0.05 | 0.05–0.15 |
| **M2a** | Terminal contrast (ends minus centre) agrees | one-sided P < 0.05 | 0.05–0.15 |
| M2b | Terminal agreement exceeds interior agreement (the bird pattern) | bootstrap over pairs, one-sided P < 0.05 | competing with M2c |
| M2c | Interior contrast (quarter points minus centre) agrees (the dense-map gradient) | one-sided P < 0.05 | competing with M2b |
| **M4** | Alignment index inherited across chromosome halves | P < 0.05, species permuted | r 0.3–0.6 |
| M5 | Alignment index agrees with the gene-based index, same species | r > 0, one-sided P < 0.05, at least 6 species | r 0.5–0.9 |
| M6 | Recombination theory: agreement stronger on the 8 largest than the 8 smallest autosomes | bootstrap, one-sided P < 0.05 | unknown |
| M3 | Net shifts agree (reported; failed control in birds) | – | – |

Primary family M1, M2a, M4: Holm correction. M2b–M2c decide terminal against gradient. M5 and M6 are secondary.

**Controls.** The control pairs must give one-sided P ≥ 0.05 for loss and for the terminal loss contrast. If either fails, no mammal loss result is interpreted.

**Minimum.** At least 10 usable test pairs and 3 control pairs. Otherwise the test is reported as not done.

## Power (`149_mammal_power.py`, one-factor model with heavy-tailed pair effects, 22 chromosomes)
| True coordination | 14 pairs | 18 pairs |
|---|---|---|
| 0 (false positives) | 3.5% | 5.5% |
| 0.049 (birds, loss) | 56% | 68% |
| 0.085 (birds, end window) | 78% | 85% |
| 0.15 (dense gene maps between species) | 96% | 97% |

## What the outcomes will mean
| Outcome | Reading |
|---|---|
| Controls fail | Mammal loss result uninterpretable; assembly artefact plausible for birds too |
| M1 passes, M2c passes | Loss placement agrees across chromosomes in mammals, along the whole chromosome. The bird terminal pattern is then probably a matter of resolution or assembly |
| M1 passes, M2b passes, M2c fails | A terminal phenomenon in mammals too; assembly at chromosome ends remains a rival unless controls of similar quality are clean |
| M1 fails | No support for generality. If the upper 95% limit is below 0.03, the effect in mammals is smaller than in birds |
| M4 passes, M1 fails | Placement is inherited, but its loss component is not detectable this way |
| M6 passes | Supports the recombination explanation; failure with M1 passing counts against it |

## Known weaknesses
- One reference (human). Pairs near human (great apes) may align better; reported with and without them.
- Assembly quality varies by species; contiguity will be checked as in the birds (`140`), after opening.
- Power is moderate at the bird effect size.
