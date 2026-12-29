# Chromosome growth across eukaryotes: code, data and tables

Python 3.10+ with numpy, pandas, scipy, matplotlib. From this folder:

    python code/04_global.py explore genus tables/global_explore_genus.csv
    python code/04_global.py confirm genus tables/global_confirm_genus.csv
    python code/04_global.py explore family tables/global_explore_family.csv
    python code/04_global.py confirm family tables/global_confirm_family.csv
    python code/05_secondary.py      # Lepidoptera, vertebrates, replicates, exponent, scale, theory
    python code/07_sensitivity.py
    python code/06_figures.py

These take a few minutes on two cores and use fixed seeds.

**One input is not in the archive because of its size (40 MB).** Before running 05, download
`2_merian_elements/ancient_fusion/lep_odb10_busco_tables_all_spp.tar.gz` from
https://github.com/charlottewright/Chromosome_evolution_Lepidoptera_MS and save it as `data/wright2024/busco.tar.gz`.

## Rebuilding from NCBI (about two hours)

    python code/01_download.py CACHE          # assemblies, chromosome lengths, taxonomy
    python code/02_download_genes.py PLAN.json OUTDIR   # vertebrate gene positions; plan in data/genes/plan.json
    python code/03_build.py CACHE data

NCBI changes daily, so a fresh download will not match exactly. The same-species replicate list was selected
interactively: one non-reference assembly per species from a different biosample, preferring a different submitter,
then the highest contig N50. Its parsed result is in `data/replicates/`.

## Contents

| Path | Holds |
|---|---|
| `data/species.csv.gz` | one row per assembly: accession, taxonomy, quality, half |
| `data/chromosomes.csv.gz` | one row per chromosome: accession, length, kind |
| `data/replicates/` | second assemblies of the same species |
| `data/genes/` | positions of shared genes in vertebrates |
| `data/wright2024/` | copies from Wright et al. 2024; check the source's licence before reuse |
| `tables/` | every result; `results.json` holds the quoted secondary values |
| `PREANALYSIS_PLAN.md` | frozen plan and addendum, with failures recorded |

Sources: NCBI Assembly, Nucleotide, Taxonomy and Gene, accessed 18 December 2026 through E-utilities.
