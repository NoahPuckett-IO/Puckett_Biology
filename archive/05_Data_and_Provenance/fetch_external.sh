#!/bin/sh
# Fetches third-party inputs. Run from anywhere. Needs curl.
set -e; A="$(cd "$(dirname "$0")/.." && pwd)"; I="$A/06_Reproducible_Code/inputs"; F="$A/12_Previous_Research/first_study"; R=https://raw.githubusercontent.com; mkdir -p "$I" "$F/phase2/data"
get() { [ -s "$1" ] || curl -sSfo "$1" "$2"; }
get "$I/fish_tree.tre" $R/eschuma/BrainScalEvol/main/actinopt_12k_treePL.tre
get "$I/bird_tree.tre" $R/evolucionario/BigBirdTree/main/RAGBackbone/BBtreeC2022.tre
get "$I/mammal_tree.tre" $R/n8upham/MamPhy_v1/master/_DATA/MamPhy_fullPosterior_BDvr_DNAonly_4098sp_topoFree_NDexp_MCC_v2_target.tre
get "$I/merian_odb10.tsv" $R/charlottewright/lep_busco_painter/cf2081c28f39111599d709883c279375dfd84697/reference_data/Merian_elements_full_table.odb10.tsv
get "$F/phase2/data/avonet.csv" $R/MorganPMathews/Biometry/main/AVONET1_BirdLife.csv
cp -n "$I/bird_tree.tre" "$F/phase2/data/BBtreeC2022.tre"; cp -n "$I/mammal_tree.tre" "$F/phase2/data/mamphy.tre"
[ -s "$F/data/species.csv" ] || gunzip -k "$F/data/species.csv.gz"
[ -s "$F/data/wright2024/busco.tar.gz" ] || echo "STILL NEEDED: download 2_merian_elements/ancient_fusion/lep_odb10_busco_tables_all_spp.tar.gz from github.com/charlottewright/Chromosome_evolution_Lepidoptera_MS and save it as 12_Previous_Research/first_study/data/wright2024/busco.tar.gz"
