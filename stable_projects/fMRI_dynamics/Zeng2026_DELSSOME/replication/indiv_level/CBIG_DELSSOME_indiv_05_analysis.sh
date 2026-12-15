#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
# Co-authored by Fang Tian
#
# Phase 5 -- export this run's numbers and write a summary report.
#
#     bash CBIG_DELSSOME_indiv_05_analysis.sh
#
# Exports this run as six CSV tables under outputs/export/, then prints a summary of what
# reproduced and what did not. The pass/fail checks run at the end of each phase.
#
# Reports on whatever exists and marks the rest incomplete, so it is worth running early.
#
# Overridable: DELSSOME_INDIV_OUT_DIR.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_indiv_00_setup_env.sh"

delssome_indiv_banner "Phase 5: export and report" \
    "exporting to ${DELSSOME_INDIV_OUT_DIR}/export"
delssome_indiv_activate_env

mkdir -p "${DELSSOME_INDIV_OUT_DIR}/export" "${DELSSOME_INDIV_OUT_DIR}/report"

python -u "${DELSSOME_INDIV_SCRIPT_DIR}/CBIG_DELSSOME_indiv_export_results.py" \
    --cmaes-dir "${DELSSOME_INDIV_CMAES_DIR}" \
    --out-dir "${DELSSOME_INDIV_OUT_DIR}" \
    --datasets $(delssome_indiv_all_ds) \
    --train-datasets ${DELSSOME_INDIV_TRAIN_DS} \
    --n-seed "${DELSSOME_INDIV_N_SEED}"

echo
python -u "${DELSSOME_INDIV_SCRIPT_DIR}/CBIG_DELSSOME_indiv_analysis.py" \
    --export-dir "${DELSSOME_INDIV_OUT_DIR}/export" \
    --out "${DELSSOME_INDIV_OUT_DIR}/report/summary.txt"
