#!/bin/sh
# External inputs, fetched 19 Dec 2026; check against data_sha256.txt
D="$(cd "$(dirname "$0")/.." && pwd)/data"; mkdir -p "$D"; cd "$D" || exit 1
R=https://raw.githubusercontent.com
curl -sSfo avonet.csv $R/MorganPMathews/Biometry/main/AVONET1_BirdLife.csv
curl -sSfo BBtreeC2022.tre $R/evolucionario/BigBirdTree/main/RAGBackbone/BBtreeC2022.tre
curl -sSfo mamphy.tre $R/n8upham/MamPhy_v1/master/_DATA/MamPhy_fullPosterior_BDvr_DNAonly_4098sp_topoFree_NDexp_MCC_v2_target.tre
sha256sum -c ../data_sha256.txt
