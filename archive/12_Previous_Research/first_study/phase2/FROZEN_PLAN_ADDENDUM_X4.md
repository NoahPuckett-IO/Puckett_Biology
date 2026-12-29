# Addendum: test X4 (written after X1-X3 were seen, before any X4 outcome was computed)
Reason: X2 (birds) failed its threshold and bird chromosome lengths look dominated by assembly error. The set-point claim therefore rests on one dataset (Wright et al. 2024). X4 tests it on butterflies and moths that study did not contain.
- **Species:** Lepidoptera absent from Wright 2024, in a genus that study placed on its tree, exactly 30 autosomes, >=90% of sequence placed, contig N50 >= 100 kb; one per genus (highest contig N50). Only the count (53 genera, 14 families) had been looked at. Some of these species entered Phase I congener pairs; no deeper comparison was ever made.
- **Tree:** the tip of the same genus in the Wright tree stands in for the new species.
- **Data:** no gene homology, so chromosomes are matched by size rank. Ranking alone can create apparent saturation, so every simulated dataset is ranked the same way before fitting.
- **Null:** Brownian change with the parameters already fitted to Wright species (rate 0.0197, noise 0.0025), lognormal branch rates (sigma 1), ranked. 40 datasets.
- **Passes** if AIC(BM)-AIC(OU) > 10 and above the largest of the 40 nulls.
- **Power:** 20 datasets under the fitted OU (0.0049, 0.0006, alpha 12.09), ranked. If fewer than half would pass, a failure is reported as uninformative rather than as evidence against.
