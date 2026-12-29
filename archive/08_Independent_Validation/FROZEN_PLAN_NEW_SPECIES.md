# Frozen plan: replication in species and genes never used before
Written 19 December 2026 while the gene positions were still downloading. Species: every NCBI-annotated ray-finned fish (136), bird (60) and mammal (77) that neither earlier study used. Genes: a new random draw (seed 20261219) of 1,500 (fishes) or 1,300 genes. A few genes may repeat from the first draw; any that do are removed.

First-set results, already seen:
- fishes: VR 0.91 (0.81–0.98), distant same-chromosome correlation −0.046 (−0.067 to −0.021). **Unexpected; suggests compensation.**
- birds: VR 1.08 (0.82–1.45), distant correlation +0.148
- mammals: VR 1.06 (0.99–1.14), distant correlation +0.047 (0.018–0.075)
- neighbours positively correlated in all three (0.24–0.31)

| Test | Replicates if |
|---|---|
| N1 locality | neighbour correlation above 0 (95% interval) in all three groups |
| N2 fish compensation | distant same-chromosome correlation has a 95% interval below 0 |
| N3 mammals | distant correlation has an interval above 0 but a mean below one quarter of the neighbour correlation |
| N4 birds | distant correlation has an interval above 0 |
| N5 no general homeostasis | VR interval not entirely below 1 in birds and in mammals |
| N6 reversion (species on the dated trees) | OU beats BM by more than 10 and more than the largest of 20 simulated Brownian datasets, in each group where it did so in the first set |

Same code and settings (`06_coherence.py`, `07_reversion.py`), no changes except input names. N2 is the test that matters most: if it fails, the fish signal is treated as chance.
