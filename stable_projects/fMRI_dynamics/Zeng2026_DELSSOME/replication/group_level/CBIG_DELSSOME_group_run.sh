#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
#
# Runs one phase, or all phases, of the group-level replication.
#
#     bash CBIG_DELSSOME_group_run.sh 01     # train the three cost predictors
#     bash CBIG_DELSSOME_group_run.sh 02     # Euler vs DELSSOME CMA-ES benchmark
#     bash CBIG_DELSSOME_group_run.sh 03     # PNC age groups
#     bash CBIG_DELSSOME_group_run.sh 04     # analysis / comparison report
#     bash CBIG_DELSSOME_group_run.sh all    # 01 -> 02 -> 03 -> 04
#
# Phases 02 and 03 are hundreds of independent runs. Run sequentially here they take
# days; on a cluster, submit one job per run instead. README.md section 5 lists the
# command each job runs and what it costs.

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${HERE}/CBIG_DELSSOME_group_00_setup_env.sh"

phase="${1:-}"

run_02_all() {
    local model arm
    for model in pFIC pMFM Hopf; do
        for arm in euler delssome; do
            bash "${HERE}/CBIG_DELSSOME_group_02_benchmark.sh" "${model}" "${arm}"
        done
    done
    python -u "${DELSSOME_GROUP_SCRIPT_DIR}/CBIG_DELSSOME_group_check_benchmark.py" \
        --output_dir "${DELSSOME_GROUP_OUT_DIR}"
}

run_03_all() {
    local arm
    for arm in euler delssome; do
        bash "${HERE}/CBIG_DELSSOME_group_03_pnc_age.sh" "${arm}"
    done
    python -u "${DELSSOME_GROUP_SCRIPT_DIR}/CBIG_DELSSOME_group_check_pnc.py" \
        --output_dir "${DELSSOME_GROUP_OUT_DIR}" --data_dir "${DELSSOME_GROUP_DATA_DIR}"
}

case "${phase}" in
    01) bash "${HERE}/CBIG_DELSSOME_group_01_train_predictors.sh" all ;;
    02) run_02_all ;;
    03) run_03_all ;;
    04) bash "${HERE}/CBIG_DELSSOME_group_04_analysis.sh" ;;
    all)
        bash "${HERE}/CBIG_DELSSOME_group_01_train_predictors.sh" all
        run_02_all
        run_03_all
        bash "${HERE}/CBIG_DELSSOME_group_04_analysis.sh"
        ;;
    *)
        echo "usage: $(basename "$0") [01|02|03|04|all]" >&2
        echo "  01  train the pFIC / pMFM / Hopf cost predictors" >&2
        echo "  02  Euler vs DELSSOME CMA-ES benchmark (3 models x 2 arms x 50 seeds)" >&2
        echo "  03  PNC age groups, pFIC only (2 arms x 29 groups)" >&2
        echo "  04  analysis: published vs replication" >&2
        exit 2
        ;;
esac
