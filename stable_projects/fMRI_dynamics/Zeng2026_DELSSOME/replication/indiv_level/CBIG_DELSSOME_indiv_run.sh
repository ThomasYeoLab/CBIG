#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
# Co-authored by Fang Tian
#
# Runs one phase, or all phases, of the individual-level replication.
#
#     bash CBIG_DELSSOME_indiv_run.sh [euler|01|02|03|04|05|all]
#
# Phases 2 and 3 fit one participant at a time and are meant to run on a cluster, one job
# per dataset or participant -- README.md section 5. Running them from here works, but for
# the 12,005 participants of phase 3 it takes months.
#
# `euler` is not one of the paper's phases and is not part of `all`: it generates the Euler
# CMA-ES ground truth phase 1 trains on, for the datasets in DELSSOME_INDIV_RERUN_DS. Run it
# before phase 1. README.md section 2.2.

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

phase="${1:-}"
case "${phase}" in
    euler) bash "${HERE}/CBIG_DELSSOME_indiv_euler_ground_truth.sh" ;;
    01) bash "${HERE}/CBIG_DELSSOME_indiv_01_train_predictor.sh" ;;
    02) bash "${HERE}/CBIG_DELSSOME_indiv_02_benchmark.sh" ;;
    03) bash "${HERE}/CBIG_DELSSOME_indiv_03_apply.sh" ;;
    04) bash "${HERE}/CBIG_DELSSOME_indiv_04_gamlss.sh" all ;;
    05) bash "${HERE}/CBIG_DELSSOME_indiv_05_analysis.sh" ;;
    all)
        bash "${HERE}/CBIG_DELSSOME_indiv_01_train_predictor.sh"
        bash "${HERE}/CBIG_DELSSOME_indiv_02_benchmark.sh"
        bash "${HERE}/CBIG_DELSSOME_indiv_03_apply.sh"
        bash "${HERE}/CBIG_DELSSOME_indiv_04_gamlss.sh" all
        bash "${HERE}/CBIG_DELSSOME_indiv_05_analysis.sh"
        ;;
    *)
        echo "usage: $(basename "$0") [euler|01|02|03|04|05|all]" >&2
        echo "  euler  generate the Euler ground truth phase 1 needs (datasets in DELSSOME_INDIV_RERUN_DS)" >&2
        echo "  01  train the individual-level cost predictor, and score it" >&2
        echo "  02  Euler vs DELSSOME on the 20 test participants of each dataset" >&2
        echo "  03  apply to all 12,005 participants, and collect their E/I ratios" >&2
        echo "  04  fit the GAMLSS normative lifespan trajectory" >&2
        echo "  05  export this run's numbers and write a summary report" >&2
        exit 2
        ;;
esac
