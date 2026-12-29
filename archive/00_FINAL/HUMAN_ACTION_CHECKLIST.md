# Remaining actions that need a person

Nothing has been submitted, published, deposited, registered or sent to anyone. Each item below needs a human decision.

**Before showing the work to anyone**

- [ ] Decide who the human authors are. They take responsibility for every claim and complete `AI_CONTRIBUTION_DISCLOSURE.md` (names, what they checked).
- [ ] Read `ONE_PAGE_SUMMARY.md`, then the manuscript `FINAL_MANUSCRIPT.pdf`. Decide whether the strongest claim is worth publishing as stated.
- [ ] Rerun the one-hour check in `02_Research_Manuscripts/EXPERT_AND_SUBMISSION_PACKAGE.md`, and if possible `06_Reproducible_Code/run_all.sh`, on your own machine (see `FINAL_REPRODUCIBILITY_REPORT.md` for the inputs it needs).
- [ ] Confirm by eye the content of supplementary figure 69 of Seixas et al. 2021 (GBE). It is the nearest prior observation, and was read only through the authors' script.

**Mammal test**

- [x] Run and reported, 21–22 December 2026. It failed (`08_Independent_Validation/MAMMAL_OUTCOME.md`).

**External validation** (what would move any finding above level 3)

- [ ] Ask one or two domain experts (`JOURNALS_AND_EXPERTS.md`) to read the work, and if possible to repeat the core test (agreement across chromosomes) with their own code on long-read or telomere-to-telomere assemblies.
- [ ] Register a public forecast: predict the placement index of species before their genomes are released (method `118_cross_set.py`), with a time stamp outside this machine (OSF or similar).
- [ ] Have a probabilist check the theorems and their priority (`04_Mathematical_Theory`).

**Publication**

- [ ] Deposit the archive (code, tables, frozen plans with hashes) in Zenodo or Dryad and add the DOI to the manuscript.
- [ ] Choose a preprint server and journal (`JOURNALS_AND_EXPERTS.md`), adapt the manuscript to its format, and finish the cover letter (`COVER_LETTER_DRAFT.md`): names, affiliations, funding, conflicts.
- [ ] Decide whether manuscript B (mathematics) goes separately.
- [ ] Submit, publish or contact anyone **only** by your own decision.

**Housekeeping**

- [ ] A leftover folder `/home/claude/rebuild4` in the workspace could not be deleted by Claude because of a safety check. It holds nothing needed.
