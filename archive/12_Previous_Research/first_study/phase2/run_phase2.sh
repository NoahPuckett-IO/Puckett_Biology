#!/bin/sh
# Rebuilds every Phase II table and figure (about 15 minutes on 2 cores). Needs numpy, pandas, scipy, matplotlib.
set -e; cd "$(dirname "$0")"; mkdir -p tables; [ -f data/avonet.csv ] || sh code/10_download_external.sh
for s in 11_audit 12_direct 13_setpoint 14_setpoint_robust 15_external 16_birds 17_groups_pivot 18_birds_explore 19_newleps 20_hardnull 205_curves 21_figures; do echo "== $s"; python3 code/$s.py; done
