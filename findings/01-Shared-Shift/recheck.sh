#!/bin/sh
# Runs the second program (JavaScript) on the stored gene positions, in a temporary copy, and prints its result.
# Expected pooled line: 180 pairs, same_sign 0.5308, p_sign 0.00005. Needs Node and gunzip.
set -e
A="$(cd "$(dirname "$0")/../../archive" && pwd)"; C="$A/06_Reproducible_Code"
T="$(mktemp -d)"; trap 'rm -rf "$T"' EXIT
mkdir -p "$T/code/independent" "$T/code/tables"
cp "$C/independent/recheck.js" "$T/code/independent/"; cp -R "$C/inputs" "$T/code/inputs"
cp -R "$A/12_Previous_Research/first_study" "$T/first"
gunzip -kf "$T/first/data/species.csv.gz" "$T/code/inputs/genes_new/insects.genes.tsv.gz"
for g in reptiles3 sharks amphibians3; do
  (cd "$T/code/inputs/genes_lineages" && cat $g.0.tsv.gz $g.1.tsv.gz $g.2.tsv.gz > ${g}_all.tsv.gz)
done
PHASE1="$T/first" node "$T/code/independent/recheck.js"
