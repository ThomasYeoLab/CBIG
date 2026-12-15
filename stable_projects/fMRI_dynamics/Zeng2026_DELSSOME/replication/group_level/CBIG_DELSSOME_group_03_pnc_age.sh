#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
#
# Phase 3 -- apply the HCP-YA pFIC pipeline to the PNC age groups (pFIC only).
#
#     bash CBIG_DELSSOME_group_03_pnc_age.sh <euler|delssome> [group]
#
# With a group number (1..29), runs that one age group. Without, runs all 29
# sequentially. On a cluster, submit one job per group instead (README.md section 5).
#
# Participants are sorted by age into 29 groups of 30-31, with 15 per group held out for
# validation. Each group runs 50 CMA-ES epochs from 5 random initializations. Keep the 5
# in one process: the E/I step pools all 250 candidates and writes EI_ratio/seed5.pth.
#
# The predictor is used as trained on HCP-YA -- no retraining or fine-tuning for PNC.
#
# Overridable: DELSSOME_GROUP_DATA_DIR, DELSSOME_GROUP_OUT_DIR, DELSSOME_GROUP_PNC_N_EPOCH.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_group_00_setup_env.sh"

arm="${1:-}"
group="${2:-}"

case "${arm}" in
    euler) train_mode="Euler" ;;
    delssome) train_mode="DELSSOME" ;;
    *) delssome_group_die "usage: $(basename "$0") <euler|delssome> [group]" ;;
esac

if [ -n "${group}" ]; then
    groups="${group}"
else
    groups="$(seq 1 "${DELSSOME_GROUP_PNC_N_GROUP}")"
fi

delssome_group_banner "Phase 3: PNC age groups (${arm})" \
    "groups: $(echo ${groups} | tr '\n' ' ')"
delssome_group_activate_env

# PNC has no diffusion data or T1w/T2w ratio, so SC, the RSFC gradient and myelin come
# from HCP-YA and travel with each group folder.
config="$(delssome_group_render_config "PNC_CMAES_main_pFIC.ini")"

if [ "${arm}" = "delssome" ]; then
    predictor="${DELSSOME_GROUP_OUT_DIR}/predictors/pFIC/predictor_model.pth"
    [ -f "${predictor}" ] ||
        delssome_group_die "DELSSOME arm needs the Phase 1 pFIC predictor: ${predictor}" \
            "(run: bash CBIG_DELSSOME_group_01_train_predictors.sh pFIC)"
fi

for g in ${groups}; do
    delssome_group_require_data "PNC/age_group/${g}"

    # Without --seed the code draws all 5 seeds itself and saves them in
    # final_state_pFIC.pth. With a seed table, --seed takes one value per initialization,
    # in seed_nbr order, and is all-or-nothing: the entry point asserts that the list
    # length equals --n_seed, so a single '-' value means this group draws all 5.
    seeds="$(delssome_group_seed pnc_age.txt "\$1 == \"${arm}\" && \$2 == ${g}")" || exit 1
    seed_arg=()
    if [ -f "${DELSSOME_GROUP_SEED_DIR}/pnc_age.txt" ]; then
        read -r -a seed_list <<< "${seeds}"
        [ "${#seed_list[@]}" -eq "${DELSSOME_GROUP_PNC_N_SEED}" ] ||
            delssome_group_die "expected ${DELSSOME_GROUP_PNC_N_SEED} seeds for ${arm}/group${g}," \
                "found ${#seed_list[@]} in config/seeds/pnc_age.txt"
        if [[ " ${seeds} " == *" ${DELSSOME_GROUP_SEED_MISSING} "* ]]; then
            echo "[note] ${arm}/group${g}: a seed in config/seeds/pnc_age.txt is '-';" \
                "drawing all ${DELSSOME_GROUP_PNC_N_SEED} fresh"
        else
            seed_arg=(--seed "${seed_list[@]}")
        fi
    fi

    output_dir="${DELSSOME_GROUP_OUT_DIR}/pnc_age/${arm}/group${g}"
    log_dir="${DELSSOME_GROUP_OUT_DIR}/logs/pnc_age/${arm}"
    mkdir -p "${output_dir}" "${log_dir}"

    echo
    echo "--- PNC ${arm} group ${g} (seeds ${seeds:-drawn by the code}) ---"
    (
        cd "${DELSSOME_GROUP_CODE_DIR}"
        python -u CBIG_DELSSOME_CMAES_main_pFIC.py \
            --mode train_val_EI \
            --config_path "${config}" \
            --input_dir "${DELSSOME_GROUP_DATA_DIR}/PNC/age_group/${g}" \
            --output_dir "${output_dir}" \
            --num_epochs "${DELSSOME_GROUP_PNC_N_EPOCH}" \
            --n_seed "${DELSSOME_GROUP_PNC_N_SEED}" --start_seed_nbr 1 \
            --train_mode "${train_mode}" \
            "${seed_arg[@]}"
    ) 2>&1 | tee "${log_dir}/group${g}.log"

    ei_map="${output_dir}/EI_ratio/seed${DELSSOME_GROUP_PNC_N_SEED}.pth"
    [ -f "${ei_map}" ] ||
        delssome_group_die "${arm}/group${g} produced no ${ei_map##*/} -- see ${log_dir}/group${g}.log"
done
