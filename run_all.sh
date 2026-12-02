#!/usr/bin/env bash
# Re-run the analyses and regenerate all scripted figures.
#   bash run_all.sh                 # analyses (results/analysis/) + figures (results/figures/)
#   BAM_DIR=/path/to/bams bash run_all.sh   # also re-extract the RAB3GAP1 data from the 9 BAMs
#
# Figure scripts read the reference tables stored in data/ (so that figures are identical to the
# article even though PyDESeq2 is not bit-reproducible across platforms, see README).
# Analysis scripts write fresh copies to results/analysis/ for comparison with data/.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONWARNINGS=ignore

run() { echo ">> $*"; python "$@"; }

echo "== 1. Analyses (A*, B7, B8) -> results/analysis/"
run scripts/analysis/A1_pydeseq2.py
run scripts/analysis/A2_merge_flags_tableS2.py
run scripts/analysis/A3_module_gsea.py
run scripts/analysis/A4_go_bp_gsea.py          # gene sets: data/external/go_bp_msigdb.tsv.gz (R export optional)
run scripts/analysis/A5_panelapp_ora.py        # PanelApp panels cached in data/external/panelapp/
if [[ -n "${BAM_DIR:-}" ]]; then
  run scripts/analysis/A6_A7_rab3gap1_bam_summary.py --bam-dir "$BAM_DIR"
else
  echo ">> A6_A7 skipped (set BAM_DIR to re-extract; summary stored in data/derived/rab3gap1_*)"
fi
run scripts/analysis/B7_brinp1_western_blot_densitometry.py
run scripts/analysis/B8_imaging_statistics.py

echo "== 2. Figures -> results/figures/"
# fig8gh_hedgehog_cdh2 draws Fig. 8g-h and assembles Figure 8 with the panels a-f SVG
# (data/figure_panels/Figure 1_261124-FBCNS.svg)
for s in fig8a-f_final fig8gh_hedgehog_cdh2 fig9_panels fig9_layout \
         figS5_panels_a-c figS5_panels_d-g figS6_cilia_heatmap figS7_secretion_modes \
         figS8ab_rab18_interactors figS8cd_gef_dependence_sterol \
         figS9a_energy_lipid_heatmap figS9_assembly; do
  run "scripts/figures/$s.py"
done
# Fig. 8b-c: needs the output tables of scripts/rab3gap1_bam/quantif_plot.bash (BAM-based, run on a
# cluster: bedtools coverage needs ~17 GB RAM per BAM). Drawn only if those tables are available.
RAB3GAP1_DIR="${RAB3GAP1_DIR:-data/derived/rab3gap1_multisample}"
if [[ -d "$RAB3GAP1_DIR/merged" ]]; then
  run scripts/figures/fig8bc_rab3gap1_ase.py "$RAB3GAP1_DIR"
else
  echo ">> fig8bc_rab3gap1_ase skipped (no $RAB3GAP1_DIR; run scripts/rab3gap1_bam/quantif_plot.bash first)"
fi
rm -f results/figures/_tmp_*
echo "Done: results/analysis/ and results/figures/"
