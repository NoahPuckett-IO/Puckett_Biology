# Biology Findings | independent computational checks | 20 December 2026

Read this update before the earlier summaries. The original files are preserved for provenance. This review used the same archived data and the original methods. It does not count as external replication. No mammal test data were obtained or opened. No requests went to the alignment server.

## What I would tell a reviewer

In the archived comparisons, chromosomes within a species pair tend to show similar differences in how DNA is distributed between their ends and interiors. The more specific bird result concerns **inferred deletions**. Across 26 bird pairs there is weak positive agreement in where those losses occur. The evidence is concentrated near one end of the chicken reference. Differences in assembly completeness remain a plausible explanation. The data do not establish a shared causal process, universal inheritance or simultaneous changes.

Lead with the broad placement observation. Report the bird result separately. The earlier 39% figure is a model-dependent variance component. No fixed universal fraction follows from it. The lower bound in the theory note has its own assumptions. Avoid presenting either number as a percentage of DNA lost. Keep all claims at their previous level or lower. No external review is claimed.

## Fresh bird checks

I recomputed slopes from the archived window summaries, without re-fetching the original alignments. All new diagnostics were chosen after seeing the results. Nominal P values and intervals are exploratory and have no family-wide correction. Pair resampling assumes the pairs act as independent units. The sign null assumes independent symmetric chromosome signs and cannot rule out common technical bias.

* Primary statistic reproduced at 0.04934. The new 100,000 sign simulations give P ≈ 0.0050. Retain the frozen analysis's corrected P = 0.0057. Only 15/26 pair scores are positive. The three highest scores supply 77.1% of the **signed sum**, a concentration measure rather than a fraction of biological variance.
* After trimming the three highest scores within both the observed and every simulated dataset, the statistic is 0.01277, P ≈ 0.0091. The original P ≈ 0.23 describes a different comparison that held the remaining pairs fixed. Neither establishes a typical species effect. These tests reuse the same data.
* Comparing both ends on the **same** 400 of 416 chromosome comparisons with five measurements and weighting species pairs equally, high-coordinate agreement was 0.0722 and low-coordinate agreement 0.0077. Their paired difference was 0.0645 (nominal 95% pair bootstrap interval 0.0037 to 0.1241). High coordinates refer to the chicken reference orientation. The end windows span 0.5–1.5 Mb from each boundary. No claim about a preferred biological arm follows. The pooled contrast averaging both ends was 0.0374 (−0.0027 to 0.0842). Cross-end agreement across different chromosomes was 0.0221 (−0.0123 to 0.0622). These sensitivity analyses have different weights from the original.
* Net-length control correction. The 12 dog, 11 mouse and 11 rat chromosomes gave coordination 0.0793, 0.4251 and −0.0868 respectively. Weighting by chromosome count recovers 0.1374. Mouse drives the positive score. The previous rat explanation needs revision. This does not identify the cause. Keep the net control marked failed.
* A vertebrate assembly comparison (PMID 36167554) includes zebra finch and Anna’s hummingbird. Excluding both corresponding species pairs yields 0.0445 (nominal P ≈ 0.0123, 24 pairs). This species-level sensitivity does not establish assembly version equivalence or address the other assemblies.
* **Pseudocount caution.** With local total T and constant lineage fraction p, log[(pT+500)/((1−p)T+500)] changes with T whenever p differs from 1/2. Consequently a constant rate ratio need not give zero slope in this implementation. Holding the observed local totals fixed and using each pair's global p produces a slope RMS of 0.184 versus 0.390 observed. These are amplitudes, not explained fractions. Subtracting that constructed log ratio before clipping and scoring yields 0.0360 (nominal P ≈ 0.0264). This is a diagnostic, not a calibrated correction. The earlier zero-pseudocount sensitivity also gave a positive score, with different exclusions. Preserve the frozen test. Seek a calibrated conditional null with clustered deletions, variable coverage, shared reference effects and assembly errors before making a mechanistic claim.

## Before any mammal outcome

Read MAMMAL_PREOPEN.md. It documents a bootstrap bug and a missing multiplicity step. Review and timestamp a separate addendum before test outcomes are inspected. Keep all original plans and scripts immutable. The supplied scripts only perform local calculations. No registration, external communication or journal submission has been made.

## Reproduce

From this folder inside the unzipped archive, with Python 3, NumPy and pandas, run:

    python bird_check.py
    python power_sensitivity.py
    python mammal_checks.py selftest

The bird script also accepts the original ZIP path as its first argument. It regenerates pair_diagnostics.csv. Console snapshots are in bird_results.txt, power_results.txt and selftest.txt. The latter is entirely synthetic. See SOURCES.md for literature, limitations and review priorities.
