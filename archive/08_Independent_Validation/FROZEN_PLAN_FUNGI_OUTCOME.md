# Outcome of FROZEN_PLAN_FUNGI.md and its addendum

Opened 20 December 2026. 133 species requested, 89 with at least 100 genes, 31 pairs, **17 usable pairs, 120 chromosomes**. The plan calls a failure "not testable" only below 10 usable pairs, so this counts.

| | Result | Verdict |
|---|---|---|
| U1, chromosomes agree | −0.078 (−0.125 to −0.024), P = 0.97 | **Failed** |
| U2, half a genome predicts the other half | r = −0.10, P = 0.62 | **Failed** |
| U3, shuffled positions show nothing | 0.005, P = 0.43 | As expected |
| U4, shared part between 0.15 and 0.75 | 0.02 (0.00–0.70) | **Failed** |

**Power.** Estimated after counting species, before any shift was looked at (`127_fungi_power.py`): with a shared part of 0.39, U1 would pass in 53% of cases if fungal shifts were as large as in insects, and in 86% if as large as in plants. They turned out a third as large as in insects. At that size the chance is 26%.

**Reading.** The claim is limited to animals and land plants. The data neither show the trait in fungi nor rule it out. The slightly negative value is not significant in a two-sided test either (P about 0.06), and we make nothing of it.

**Note on the download.** It was started as one worker and split into three to save time. All three had the same list of finished requests, and all 444 requests were completed. *Schizosaccharomyces pombe* returned no genes under the planned search and did not contribute names.
