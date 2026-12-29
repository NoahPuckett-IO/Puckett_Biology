# Frozen plan: the locality result in other insects
Written 20 December 2026, before any insect gene position was downloaded. Only species counts were known.
All NCBI-annotated Diptera, Hymenoptera and Lepidoptera with chromosome-level assemblies. Lepidoptera that are in Wright et al. 2024 are removed, so that group is an independent replication. Coleoptera are reported only if at least 20 species qualify. Genes: 900 random *Tribolium* genes matched by identical RefSeq description, single-copy in the species.
Diptera and Hymenoptera rearrange chromosomes more than Lepidoptera, so fewer regions will be conserved. A group counts only if at least 100 regions and 200 distant same-chromosome pairs remain (regions conserved in at least half the species, as before).

| Test | Supported if |
|---|---|
| I1 local sharing | neighbour correlation above 0 (95% interval) |
| I2 loss with distance | distant same-chromosome correlation below one quarter of the neighbour correlation |
| I3 no homeostasis | interval of the variance ratio not entirely below 1 |

Code: `06_coherence.py`, unchanged.
