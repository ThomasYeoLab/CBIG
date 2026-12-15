#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
#
# Phase 1 -- train the three DELSSOME cost predictors (pFIC, pMFM, Hopf).
#
#     bash CBIG_DELSSOME_group_01_train_predictors.sh [pFIC|pMFM|Hopf|all]   (default: all)
#
# Each predictor trains on the (parameter, cost) samples saved by Euler CMA-ES runs in
# $DELSSOME_GROUP_DATA_DIR/param_dataset/<model>/. Generating them is not part of this
# suite; see README.md section 2.
#
# Uses a GPU when one is visible, otherwise CPU (much slower). Roughly 3 h per model on
# one RTX 3090.
#
# Overridable: DELSSOME_GROUP_DATA_DIR, DELSSOME_GROUP_OUT_DIR, DELSSOME_GROUP_CONDA_ENV.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_group_00_setup_env.sh"

selection="${1:-all}"
case "${selection}" in
    pFIC | pMFM | Hopf) models="${selection}" ;;
    all) models="pFIC pMFM Hopf" ;;
    *) delssome_group_die "usage: $(basename "$0") [pFIC|pMFM|Hopf|all]" ;;
esac

delssome_group_banner "Phase 1: train cost predictors" "models: ${models}"
delssome_group_activate_env

# pFIC uses the from-scratch trainer; pMFM and Hopf use the finetuner entry point, which
# also covers training from scratch (their configs set finetuning = False).
config_for() {
    case "$1" in
        pFIC) echo "DELSSOME_train.ini" ;;
        *) echo "DELSSOME_finetune_$1.ini" ;;
    esac
}
entry_point_for() {
    case "$1" in
        pFIC) echo "CBIG_DELSSOME_predictor_trainer.py" ;;
        *) echo "CBIG_DELSSOME_finetuner.py" ;;
    esac
}

for model in ${models}; do
    # One invocation trains and then tests, so all three splits must be present.
    delssome_group_require_data "bootstrap_mats/train.mat" "bootstrap_mats/val.mat" \
        "bootstrap_mats/test.mat" "param_dataset/${model}"

    seed="$(delssome_group_seed_one predictors.txt "\$1 == \"${model}\"" "model '${model}'")" || exit 1
    seed_arg=()
    [ -n "${seed}" ] && seed_arg=(--seed "${seed}")

    config="$(delssome_group_render_config "$(config_for "${model}")")"
    log_dir="${DELSSOME_GROUP_OUT_DIR}/logs/predictors"
    mkdir -p "${log_dir}" "${DELSSOME_GROUP_OUT_DIR}/predictors/${model}"

    echo
    echo "--- ${model}: seed ${seed:-drawn by the trainer} ---"
    # The trainer saves the seed in the checkpoint.
    (
        cd "${DELSSOME_GROUP_CODE_DIR}"
        python -u "$(entry_point_for "${model}")" --config_path "${config}" "${seed_arg[@]}"
    ) 2>&1 | tee "${log_dir}/${model}.log"
done

echo
echo "Comparing the trained predictors against the released ones..."
python -u "${DELSSOME_GROUP_SCRIPT_DIR}/CBIG_DELSSOME_group_check_predictors.py" \
    --output_dir "${DELSSOME_GROUP_OUT_DIR}" --models ${models}
