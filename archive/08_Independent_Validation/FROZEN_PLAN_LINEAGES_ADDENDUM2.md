# Second addendum to FROZEN_PLAN_LINEAGES.md: is the shared shift episodic?

Written 20 December 2026, before any new-lineage result was computed. The download is still running.

In the old data the shared shift is not a steady fraction of regional change. It is close to zero in most species pairs and large in a few (`97_episodic.py`). Two predictions for the new lineages, pooled over sharks, reptiles, amphibians and invertebrates:

| | Prediction | Passes if |
|---|---|---|
| E1 | A heavy-tailed shift (Student t) fits better than a steady normal one | parametric bootstrap of the steady model, 400 redraws, P < 0.05 |
| E2 | The episodic mixture with **all parameters fixed from the old groups** predicts the new pairs better than the steady model fixed the same way | log-likelihood gain above 0 |

The frozen prediction L7 (mean share 0.415) stands and is reported as written. If shifts are episodic, that mean rests on few pairs and its interval should be wide.

Script: `99_lineages_episodic.py`.
