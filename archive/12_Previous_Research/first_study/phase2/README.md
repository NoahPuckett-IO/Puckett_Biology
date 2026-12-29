# Phase II package
Start with `manuscript_v2.md`, then `CLAIMS_LEDGER.md`.

| File | Contents |
|---|---|
| `manuscript_v2.md` | Revised manuscript, with novelty and priority table |
| `CLAIMS_LEDGER.md` | Which first-study claims survived, changed or failed |
| `THEORY.md` | Derivations and falsifiers |
| `adversarial_review_2.md` | Hostile self-review |
| `FROZEN_PLAN_PHASE2.md`, `FROZEN_PLAN_ADDENDUM_X4.md` | External test plans, each with a `.sha256` file that holds its hash and time |
| `fig4_artefact.png`, `fig5_audit.png`, `fig6_setpoint.png` | Figures (1–3 belong to the first version) |
| `code/`, `tables/` | Analysis scripts and every number quoted |

**Rebuild:** unpack this inside the first package's folder as `phase2/`, beside its `code/`, `data/` and `tables/`, then run `sh phase2/run_phase2.sh`. It downloads AVONET and two trees from GitHub and checks them against `data_sha256.txt`. They are not redistributed here.

`18_birds_explore.py` was written after the bird result was seen and is exploratory. Scripts 11–14, 17 and 20 re-analyse first-study data and are internal validation.
