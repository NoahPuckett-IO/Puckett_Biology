# Frozen plan: do end-versus-middle shifts coincide across chromosomes in land plants?

Written 20 December 2026, while plant gene positions were still downloading and before any plant region length was computed. The SHA-256 of this file is stored beside it.

**Why plants.** Every animal group here was explored before the normalisation-free test existed. Plants are a separate kingdom, untouched in this project's region work.

**Data.** NCBI Gene positions for all 178 annotated land plants in our species table. Genes: descriptions borne by one gene in grape and one in rice, up to 1,500 drawn with seed 20261220 (`60_plants_download.py`). Only genes found once in a genome and placed on a chromosome are used.

**Pairs.** `pairwise.taxonomy_pairs` on the NCBI lineage, species sorted by taxon number: at most one pair per taxonomic node, nothing passed upward from a node with three or more free species. 74 pairs before quality rules. Pairs with fewer than 40 shared genes drop out, as do chromosomes with fewer than 8 intact regions and pairs with fewer than 4 such chromosomes.

**Statistic.** `pairwise.frames`, then `52_shift_axes.slopes`, then `50_shift.test` with 10,000 sign flips, exactly as in `61_pairwise_power.py`. The *position* slope is the change with end-ness after removing the trend with region length inside the same chromosome. Coordination is its cross-chromosome correlation.

**Predictions**
| | Prediction | Passes if |
|---|---|---|
| P1 (primary) | Position slopes coincide across chromosomes | one-sided p < 0.05 and coordination > 0 |
| P2 | Length slopes coincide across chromosomes | one-sided p < 0.05 (Holm with P1) |
| P3 | Control: regions given random labels show nothing | p > 0.05 |
| P4 | In plants, growth is expected to fall mainly near centromeres, so the pair's mean position slope correlates *negatively* with its median length change | Spearman rho < 0, one-sided p < 0.05 |

P4 is the prediction of existing repeat-accumulation theory. In birds and fishes the sign was positive.

**Power, with this code** (`tables/pairwise_power.csv`; 40 pairs, 7 to 12 chromosomes each). Position: 98 to 100% for an effect like Lepidoptera or fishes; 27 to 65% for one like birds or the first mammal set. Length: 85 to 100% except birds (11 and 59%). False positives 1 to 9% at a nominal 5% (150 simulations each).

**If fewer than 20 pairs survive**, the test is reported as underpowered, whatever the result. A failure of P1 will not be called absence unless the upper 95% limit is below 0.03.
