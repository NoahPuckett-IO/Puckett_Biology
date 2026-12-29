# Addendum to FROZEN_PLAN_REPEATS.md

20 December 2026, 15:31 UTC. The download of the first track is running. We have seen which genomes returned data, and no repeat value.

**Problem.** Some genomes have no single `repeatMasker` track. That track also relies on shared libraries, which are poor for many fishes. The plan named this weakness.

**Change.** UCSC also serves a `repeatModeler` track, built from repeats found anew in each genome. We run the same test on it, with the same pairs, windows, measure and thresholds (`106_repeats_modeler_download.py`, `107_repeats_modeler_test.py`).

**Which one decides.** The `repeatModeler` version, because every genome is treated the same way. The first version is reported as planned. If the two disagree, we call the question open.
