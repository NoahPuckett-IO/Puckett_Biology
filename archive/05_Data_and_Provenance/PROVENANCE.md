# Data and provenance

| Data | Source | In this archive? |
|---|---|---|
| Chromosome lengths, 8,699 species | NCBI, 18 December 2026 | Yes, `12_Previous_Research/first_study/data` |
| Vertebrate gene positions, first set | NCBI Gene, 18 December 2026 | Yes, same place |
| Vertebrate gene positions, new species and genes (136 fishes, 60 birds, 77 mammals) | NCBI Gene, 19 December 2026 | Yes, `06_Reproducible_Code/inputs/genes_new` |
| Insect gene positions (183 species, 900 gene descriptions) | NCBI Gene, 20 December 2026 | Yes, same place |
| Land plant gene positions (178 species, 1,500 gene descriptions) | NCBI Gene, 20 December 2026 | Yes, same place (`plants_all.tsv.gz`) |
| Amphibian gene positions (18 species) | NCBI Gene, 18 December 2026 | Yes, `12_Previous_Research/first_study/data/genes` |
| Lepidoptera gene positions | Wright et al. 2024, https://github.com/charlottewright/Chromosome_evolution_Lepidoptera_MS | No. `fetch_external.sh` says where to get it |
| Lepidoptera tree, chromosome and repeat tables | Same study | Yes, `12_Previous_Research` |
| Merian element table | https://github.com/charlottewright/lep_busco_painter | Fetched by script |
| Fish tree | Rabosky et al. 2018, GitHub copy; MD5 matches the one listed for the Zenodo copy | Fetched by script |
| Bird tree | Claramunt et al. 2025, BigBirdTree repository | Fetched by script |
| Mammal tree | Upham et al. 2019, MamPhy_v1 repository | Fetched by script |
| Bird measurements | AVONET (Tobias et al. 2022), public GitHub copy | Fetched by script |

NCBI data: see NCBI's policies at https://www.ncbi.nlm.nih.gov/home/about/policies/
Third-party files are fetched from their sources, and not copied here, because we did not confirm every licence.
SHA-256 sums of the inputs: `inputs_sha256.txt`.

## Added in the last round, 20 December 2026

| Data | Source | In this archive? |
|---|---|---|
| Gene positions, 154 usable species of sharks, reptiles, amphibians and invertebrates | NCBI Gene | Yes, `06_Reproducible_Code/inputs/genes_lineages` |
| Coordinates and GC of named protein-coding genes, 108 genomes, including 16 mouse strains and breeds of pig, cattle, duck and dog | Ensembl release 116, BioMart | Yes, `inputs/ensembl.tar.xz`. Genes without a name were dropped and Ensembl gene IDs replaced by running numbers (`93b_slim_ensembl.py`); results are the same |
| Repeats in windows at chromosome ends and middles | UCSC Genome Browser API, tracks `repeatMasker` and `repeatModeler` of the assembly hubs | Only the summary per window, `inputs/repeats_windows*.csv` |
| Gene positions in fungi, by 1,400 gene descriptions | NCBI Gene, 20 December 2026 | Yes, `inputs/genes_fungi/fungi.*.tsv.gz` |
| Recombination maps of flowering plants | Brazier & Glémin 2022, their GitHub repository (MIT licence) | No, 1.3 GB. Set `BRAZIER` to its folder `data-cleaned/marey_maps` to rerun script 84 |

| Alignment nets: 52 birds on chicken (galGal6), and two assemblies each of dog, mouse and rat on human (hg38), in 1-Mb windows | UCSC Genome Browser API, tracks `net<Assembly>`, 20 December 2026 | Only our summaries per window, `tables/nets_species_windows.csv.gz` and `nets_pair_windows.csv.gz`. Raw rows are not redistributed; `131_nets_download.py` fetches them again |
| Analysis scripts of Seixas et al. 2021 | Their public GitHub repository, version of 17 February 2024 | No. Read only, to learn what their supplementary figure 69 shows |
| External audit | Supplied by the user, 20 December 2026 | Yes, `09_Statistical_Audits/external_audit`, unchanged |

The download scripts 86, 93, 104, 106, 131 and 115 (modes `names` and `download`) use the request clients of the research tools in which this work was done. Elsewhere, replace the one call that fetches data.

## Eighth round
No new data were downloaded. The recombination maps of Haenel et al. 2018 (Dryad) were wanted for a mechanism test; the host is not allowed from this session and was not pursued. Bird body masses: AVONET, already fetched by `fetch_external.sh`.

## Ninth round (21 December 2026)
- **No new data were downloaded.** No UCSC request was made. The next eligible UCSC request is not before 21 December 2026, 21:00 UTC; see `RESEARCH_STATE.md`.
- `00_NEXT_AUDIT/` was supplied by the user. It was written by another AI system (ChatGPT, per its `PROVENANCE.txt`) and is kept unchanged. Its `SHA256SUMS.txt` verifies. Its scripts were read before running and were run isolated (`python -I`) on a scratch copy. They import this archive's tables, so agreement with them is computational reproducibility only.
- `dryad_file_index.txt` (from the audit) lists 67 recombination-map file names from Haenel et al. 2018. Only three are bird maps (chicken, zebra finch, collared flycatcher). The files themselves were not fetched: datadryad.org is not reachable from this workspace, and no workaround was tried.
- GC windows (`157`) use two files already on disk, both from Ensembl BioMart for the chicken assembly GRCg7b, fetched in an earlier round: gene positions `inputs/ensembl/ggallus_gene_ensembl.tsv` and gene GC `inputs/ensembl_gc/ggallus.tsv`. The nets use galGal6, so windows are matched by relative position.

## Final round (21 December 2026)
- No new data were downloaded, and no UCSC request was made before the mammal stage-1 time. Analyses `159` and `160` use stored frames: `inputs/frames_*.pkl`, made by this project's own scripts from the gene tables listed above.
- Literature: web and PubMed searches; six DOIs checked against Crossref (`10_Literature_and_Novelty/FINAL_PRIOR_ART_UPDATE.md`).

## Mammal alignments (21–22 December 2026)
UCSC netAlign tables on hg38 for 28 assemblies (`tables/mammal_assemblies.csv`, `mammal_selection.csv`), through the gene-regulation plugin client: 1,321 + 1,400 requests, one per second. Raw rows are not redistributed; the derived window tables are included.
