#!/bin/sh
# Rebuilds every table and figure of the two manuscripts from the stored inputs. About 95 minutes on 2 cores.
# Needs Python 3 with numpy, pandas, scipy, matplotlib. First run ../05_Data_and_Provenance/fetch_external.sh
set -e; cd "$(dirname "$0")"; mkdir -p tables; export BF="$(cd .. && pwd)"; export PHASE1="${PHASE1:-$BF/12_Previous_Research/first_study}"; export PYTHONPATH="$PWD"; export PYTHONWARNINGS=ignore
P() { echo "== $*"; python3 "$@"; }
P test_regions.py; P 01_build_lepidoptera.py; P 04_build_vertebrates.py; P 22_build_new.py; P 24_build_insects.py
P 02_scale_lepidoptera.py; P 03_structure_lepidoptera.py; P 05_fusions_lepidoptera.py; P 09_clock.py
P 06_coherence.py lep:4; P 06_coherence.py fishes:1 birds:1 mammals:1; P 06_coherence.py fishes_new:1 birds_new:1 mammals_new:1; P 06_coherence.py lepidoptera:1 diptera:1 hymenoptera:1; MINP=10 P 06_coherence.py lepidoptera:1
for g in lep fishes birds mammals fishes_new birds_new mammals_new; do P 07_reversion.py $g; done
P 08_axes.py; P 08_axes.py fishes_new birds_new mammals_new; P 12_vr_calibration.py; P 13_sensitivity.py; P 15_fish_ends.py; P 16_ends.py; P 16_ends.py lepidoptera:1 diptera:1 hymenoptera:1; MINP=10 P 16_ends.py lepidoptera:1 diptera:1 hymenoptera:1; P 17_end_axis.py
P 10_calibration.py; P 11_ratio_total_data.py; P 14_theorem_checks.py
P 40_build_reptiles.py; P 41_power_reptiles.py; MINP=12 P 06_coherence.py squamates:1; MINP=12 P 16_ends.py squamates:1; mv tables/ends_insects_min12.csv tables/ends_squamates.csv; P 42_ends_by_chromosome_size.py
P 50_shift.py; P 51_shift_controls.py; P 52_shift_axes.py; P 53_profile.py; P 54_fused_ends.py; P 58_share.py; P 59_fused_placebo.py; P 61_pairwise_power.py
P 55_fused_vertebrates.py design; P 55_fused_vertebrates.py open; P 56_design_other.py; P 57_other_groups.py; gunzip -c inputs/genes_new/plants_all.tsv.gz > inputs/genes_new/plants.genes.merged.tsv; P 70_plants_test.py; rm -f inputs/genes_new/plants.genes.merged.tsv; P 71_confirmed_groups_attacks.py
P 72_size_halves.py; P 62_compensation_bound.py 40; P 63_theorem_independent.py
[ -d inputs/ensembl ] || tar xJf inputs/ensembl.tar.xz -C inputs
P 85_precision.py; P 81_gene_bodies.py; P 82_global_mode.py; P 87_scaling.py; [ -d "$BRAZIER" ] && P 84_recombination.py || echo "84 skipped: set BRAZIER to the maps of Brazier and Glemin (see PROVENANCE)"
P 91_spatial_scale.py; P 92_two_sources_corrected.py; P 83_error_vs_time.py; P 90_unknown_ratio.py; P 94_gc_test.py open; P 95_fixed_landscape.py; P 96_robustness.py; P 97_episodic.py; P 98_pair_level.py; P 100_episode_quality.py
P 88_lineages_test.py open; P 99_lineages_episodic.py; P 102_episodes_two_sources.py; P 103_relative_absolute.py; P 108_who_changed.py; P 101_figure_tables.py; P 105_repeats_test.py; P 107_repeats_modeler_test.py; P 109_repeats_precision.py
# 80 and 89 are kept as first run (with one species mix-up); 92 reruns both correctly. 86, 93, 104 and 106 are downloads.
P 110_two_ends.py open; P 111_active_end.py; P 113_two_ends_dense.py; P 112_trait.py; P 114_trait_tests.py; P 116_components.py; P 117_share_calibration.py; P 118_cross_set.py open; P 119_cross_set_strict.py open; P 120_size_confound.py
P 115_fungi.py open; P 125_fungi_share.py; P 127_fungi_power.py; P 127_fungi_power.py after
command -v node >/dev/null && { gunzip -kf inputs/genes_new/insects.genes.tsv.gz 2>/dev/null || true; node independent/recheck.js; node independent/recheck_lep.js; } || echo "second program skipped: needs Node"
P 121_size_share.py; P 122_figureF_tables.py; P 123_size_within_clades.py; P 124_inheritance_beyond_size.py; P 126_batches.py
P 130_noise_free_share.py; P 133_specifications.py; P 134_dense_share.py; P 135_cross_set_detail.py; P 136_share_model.py; P 138_audit_isolate.py; P 139_two_dial_algebra.py
# alignments: 131 downloads (needs the UCSC client, see PROVENANCE) and '132 summarise' reads its raw files; the two window tables it makes are in tables/
P 132_nets_test.py design; P 132_nets_test.py open; P 137_two_dials.py synthetic; P 137_two_dials.py open; P 140_nets_confounds.py; P 141_nets_vs_genes.py
# eighth round (140, 146, 147 read the raw nets of 131)
P 142_loss_falsify.py; P 143_factor_theory.py; P 145_loss_mechanisms.py; P 146_terminal.py; P 147_bird_index_assembly.py; P 148_terminal_or_gradient.py; P 152_dense_terminal.py; P 149_mammal_power.py; P 149_mammal_power.py 22
P 153_verify_third_audit.py; P 155_pseudocount_null.py; P 156_coverage_matrix.py; P 157_gc_windows.py; P 158_regression_calibration.py; P 154_mammal_addendum.py selftest; P 159_fungal_exception.py; P 160_amount_null.py
# mammal test (frozen + addendum): K=<plugin kernel> STAGE=1 then STAGE=2 at least 24 h later: 150_mammal_nets_download.py; then 151 summarise; 154 check; ../00_NEXT_AUDIT/mammal_checks.py design tables; 151 open; 154 after; mammal_checks.py review
P 151_mammal_nets_test.py open; P 154_mammal_addendum.py after  # 162 reads the raw nets
P 30_figures.py; P 31_figures.py; P 32_figure_E.py; P 33_figure_F.py; P 34_figure_G.py; P 35_figure_H.py; P 36_figure_I.py; P 37_figure_J.py
