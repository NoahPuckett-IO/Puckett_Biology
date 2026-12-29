# Cross-lineage expansion: design (draft, not yet frozen)

Written 21 December 2026. **No data for any lineage named here has been downloaded.** This design will be frozen and hashed together with its download and test scripts before the first download. It runs **after** the mammal alignment test has been opened (see `RESEARCH_STATE.md`). That order follows the request that expansion follow mammalian validation, and the third audit's advice to understand the controls first.

## Two questions that must not be mixed

| | Question | Data | Where it has been tested |
|---|---|---|---|
| **Q1 (placement)** | Do the chromosomes of a species pair shift genes and inter-gene regions toward ends or middles in the same direction more often than chance? | Gene coordinates on chromosome-level assemblies (NCBI Gene, Ensembl) | 15 sets: animals and land plants pass; fungi fail (`COVERAGE_MATRIX.md`) |
| **Q2 (loss)** | Is it specifically **DNA loss** whose placement agrees across chromosomes? | Whole-genome alignment nets, which separate bases lost from bases gained | Birds only. The frozen test passed, but the result is marginal against a calibrated null. The frozen mammal test failed (22 December) |

Q1 can be extended widely with existing allowances (NCBI, Ensembl). Q2 can only be extended where UCSC (or another provider) publishes alignment nets. Each such reference costs a separate daily allowance.

## Stage E1: Q1 in new lineages (NCBI and Ensembl gene annotations)

**Selection rule** (to be frozen). The rule is mechanical, applied to NCBI's list of annotated genomes:
1. Take every eukaryotic species in the target groups below that has a chromosome-level annotated assembly, excluding species this project has ever used.
2. Form disjoint closest pairs by NCBI taxonomy, at most one pair per taxonomic node (`pairwise.taxonomy_pairs`).
3. Drop species with fewer than 100 placed genes.
4. For each species with two chromosome-level assemblies, add a same-species pair as a control.

| Target group | Why | Expected pairs (rough guess; not used in any test) | Power concern |
|---|---|---|---|
| Fungi, larger sample (Saccharomycetaceae, Aspergillus, Fusarium) | **The one failure** (−0.078; bootstrap 95% −0.125 to −0.024). Need to know whether it is real, compositional, or underpowered | 15–30 | Few chromosomes (7–16) |
| Kinetoplastids (Leishmania, Trypanosoma) | 34–36 chromosomes: high power per pair; a distant eukaryotic branch | 3–6 | Few chromosome-level species |
| Apicomplexans (Plasmodium) | 14 chromosomes, many species; strong subtelomeric biology | 5–10 | Extreme AT bias |
| Nematodes (Caenorhabditis and others) | Holocentric, like Lepidoptera, which show the strongest signal | 3–8 | 6 chromosomes |
| Diptera (Drosophila), Hymenoptera, Coleoptera beyond the current set | Many assemblies; tests within insects | 20+ | Drosophila has only about 5 arms |
| Green algae, red algae, brown algae, diatoms, oomycetes | Non-plant, non-fungal eukaryotes | 0–5 each | Often too few chromosome-level pairs: record as untestable, not as failed |
| Lampreys, hagfish, lungfish, coelacanth, tunicates, lancelets | Fill vertebrate and chordate gaps | 0–3 each | Mostly too few pairs |
| Monotremes, marsupials | Mammalian depth | 1–3 | Few pairs |

**Tests** (to be frozen):
- **E1 (per group):** precision-weighted shift coordination (`85_precision`), one-sided. Holm over the groups with at least 5 usable pairs. Groups below that are described, not tested.
- **E2:** same-species controls, P ≥ 0.05 required. If a group's control fails, that group is not interpreted.
- **E3:** terminal or gradient. Repeat after dropping the outer 10% of each chromosome.
- **E4:** shared share, against 0.415 (0.300–0.545), as in L7.
- **E5 (fungi only):** is the negative value compositional? Recompute on synthetic fungal genomes with each species' chromosome number and gene density and no shared signal. Also run a direct sum-constraint check.

**Power** (to be frozen with the plan): for each group, the 80%-power detectable coordination is 2.49 × the sign-flip null SD, as in the coverage matrix. A failure is called **"underpowered"** when that value exceeds 0.10.

## Stage E2: Q2 in other references (UCSC nets, separate allowance days)

Only after the mammal test is complete. On a new allowance day, one listing call per candidate reference checks which nets exist:
- `dm6`: Drosophila species
- `ce11`: Caenorhabditis
- `danRer11`: fishes
- `mm39`: rodents

A reference with at least 10 usable disjoint pairs gets a frozen plan modelled on the mammal plan and addendum: controls first, Holm, corrected bootstrap, calibrated pseudocount null, both stages complete. With fewer pairs it is recorded as **untestable for Q2**.

## What would decide the general question

| Pattern | Reading |
|---|---|
| Q1 passes in most new lineages (controls clean), and the fungal negative is compositional or vanishes with more pairs | Placement coordination is a **general feature** of eukaryotic chromosome evolution, possibly excepting fungi |
| Q1 passes in animals and plants only, and fungi stay negative | **Lineage-specific**, with fungi a true exception; look for causes in fungal chromosome biology (subtelomeric gene families, small chromosomes) |
| Q2 passes in mammals and one other reference against the calibrated null | Loss is a real component, not just placement |
| Q2 marginal or absent everywhere | The loss interpretation is **not supported**; placement is the defensible claim |
| Same-species controls fail in new groups | **Method artefact** suspected: stop and diagnose before interpreting anything |
