# Code
Run `sh ../05_Data_and_Provenance/fetch_external.sh`, then `sh run_all.sh`. Every number in manuscripts A and B is in `tables/`.

| Script | Purpose | Kind |
|---|---|---|
| `regions.py`, `ratiototal.py` | Libraries; `test_regions.py` checks the likelihood | – |
| `01`, `04`, `22`, `24` | Build regions | – |
| `02`, `03`, `05`, `09` | Lepidoptera: scale, structure, fusions, clock | Exploratory |
| `06`, `07` | Local sharing; set point | Frozen for vertebrates, new species, insects |
| `08`, `13`, `15`, `16`, `17` | Trends, sensitivity, chromosome ends | Exploratory (`16` frozen for new Lepidoptera) |
| `10`, `11`, `12`, `14` | Calibration, power, theorem checks | – |
| `20`, `21`, `23` | NCBI downloads (already done) | – |
| `40`, `41` | Squamates: regions; power check before the frozen test | Frozen |
| `42` | Ends pattern on large and small chromosomes | Exploratory |
| `50`–`109` | Shared shift: tests, controls, lineages, base composition, repeats | See `run_all.sh` and the plans |
| `110` | Two halves of each chromosome | Frozen |
| `111`, `113` | Calibration and dense maps for it | Exploratory |
| `112`, `114`, `117` | Placement index on trees; reliability; size; calibration of the shared part | Exploratory |
| `115` | Fungi | Frozen |
| `116` | Shared and chromosome-specific parts; classes against a continuum | Exploratory (frozen for fungi) |
| `118`, `119` | Prediction across data sets; strict version | Frozen |
| `120`, `121`, `123`, `124` | Genome size as a rival explanation | Exploratory |
| `126` | Sequencing centre as a rival explanation | Exploratory |
| `130`, `133`, `134`, `136` | Shared part without a noise model; 72 ways of analysis; dense maps; other variance models | Exploratory, prompted by the external audit |
| `135` | Strict test across data sets with every split saved, and size removed in two ways | Exploratory; saves what the audit asked for |
| `138` | Where the audit's numbers differ from ours | Audit |
| `131`, `132`, `124_core` | Bird alignments: download, test of net length, loss, gain and inheritance | **Frozen** |
| `137` | Two dials on one landscape | **Frozen** |
| `139` | Check of the theory's formulas | – |
| `140`, `141` | Contiguity, failed control, never-used species; alignment index against gene index | Exploratory |
| `142`, `145`–`147` | Attacks on the bird loss result; mechanisms; terminal windows; index against assembly | Exploratory |
| `143` | One-factor model: Sheppard, unanimity, share bound | – |
| `148`, `152` | Gradient or chromosome ends, all groups and dense maps | Exploratory |
| `149`, `150`, `151` | Power, download and test for mammals | **Frozen; run 21–22 December; failed** |
| `153` | Independent verification of the third audit (bootstrap, Holm, power, controls, pseudocount, matched ends) | Audit check |
| `154` | Mammal addendum: completeness check, corrected bootstrap, Holm, calibrated null, M4 refit, ends (`selftest`, `check`, `after`) | **Hashed addendum; run 22 December** |
| `155` | Calibrated pseudocount null for bird W2; bird W4 with h refitted | Exploratory, after the audit |
| `156` | Coverage matrix from existing tables | Summary |
| `157`, `158` | GC windows from Ensembl chicken; calibrated covariate adjustment | Exploratory |
| `36_figure_I.py` | Figure I | Figure |
| `159` | Fungal exception: exact two-sided P, pipeline null, per-pair contributions, signal to noise by set | Final round, exploratory |
| `160` | Amount-preserving null for gene-based agreement, all sets | Final adversarial test |
| `37_figure_J.py` | Figure J (final attacks) | Figure |
| `162_mammal_followups.py` | Follow-ups to the opened mammal test (needs the raw nets) | Exploratory |
| `161_compare_rebuild.py` | Compares a clean rebuild's tables with the delivered ones | Reproducibility |
| `independent/recheck.js`, `recheck_lep.js` | Second program | – |
| `30`–`35`, `122` | Figures | – |

`vert.py` comes from the first study. `07_reversion.py` gained one repair after its first runs: it restarts the optimiser when a set-point fit is worse than drift. Verdicts did not change.
