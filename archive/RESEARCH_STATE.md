# Research state: how to resume

**To resume, the instruction "Continue" is enough.** Read this file, then `DISCOVERY_VALIDATION_LEDGER.md` and `CLAIMS_LEDGER.md`.

## Where things stand (22 December 2026): closed
The last planned test (mammal alignments) was opened and failed; see `08_Independent_Validation/MAMMAL_OUTCOME.md`. No scheduled work remains. What is left needs people: `00_FINAL/HUMAN_ACTION_CHECKLIST.md`. The items below are ideas for others, not planned work.

## Rules to keep
- Freeze and hash a plan before opening confirmation data. Check power with the exact code first. Never edit a frozen file; add an addendum.
- Label anything else exploratory. Report failed predictions.
- **Choose the unit of the null to fit the question.** Flip chromosomes to ask whether chromosomes agree. Flip species pairs to ask whether two quantities are linked. Simulate or permute on the tree to ask about inheritance.
- **When a score is averaged over random splits, use the same null draws for every split.** Otherwise the null is far too narrow.
- Do not read timing, cause or simultaneous change out of comparisons between living species.
- Match species by full name, never by a short name (`species_keys.py`).
- Move a finding up the ledger only for the evidence its level names.

## Possible future investigations
1. **Loss in more mammals.** The frozen test failed with 11 pairs; only a larger, newly frozen set could say more.
2. **Cross-lineage stage E1** (`PLAN_CROSS_LINEAGE_EXPANSION.md`): freeze, then fungi (larger sample, synthetic-genome check of the negative value), kinetoplastids, apicomplexans, nematodes, Diptera, Hymenoptera, Coleoptera, algae, oomycetes, cyclostomes, monotremes and marsupials. Record groups with fewer than 5 pairs as untestable.
3. **Cross-lineage stage E2** (loss): listing calls on `dm6`, `ce11`, `danRer11`, `mm39`, each on a new allowance day; freeze per reference.
4. **Long-read birds.** W2 and W3 on long-read assemblies only, with the calibrated null.
5. **Recombination and loss in birds.** The Haenel et al. 2018 Dryad record lists bird maps for chicken, zebra finch and collared flycatcher only (`00_NEXT_AUDIT/dryad_file_index.txt`). None is a sister pair in our set, and datadryad.org is not reachable from this workspace. Not feasible with these data.
6. **Inheritance beyond size, frozen**, in genomes released after 20 December 2026.
7. Second program for the strict cross-set test and the shared fraction.
8. One end or two: centromeres from long-read assemblies.
9. Seixas et al. 2021 supplementary figure 69: still read only indirectly (the audit also could not view it). Heitz 1933 and 1957, Fotopoulos & He, Bryc 1988 unread.

## Practical notes
- Rebuild: `05_Data_and_Provenance/fetch_external.sh`, then `06_Reproducible_Code/run_all.sh`.
- NCBI Gene: keep each address under about 3,000 encoded characters. Three polite workers are three times as fast as one; give all three a copy of the list of finished requests.
- UCSC assembly hubs accept `chr1`-style names for NCBI assemblies. One request a second.
- BioMart throttles after some 20 full tables in a row; wait as long as it says.
- `*.pkl` files are rebuilt by scripts and are not in the archive.
