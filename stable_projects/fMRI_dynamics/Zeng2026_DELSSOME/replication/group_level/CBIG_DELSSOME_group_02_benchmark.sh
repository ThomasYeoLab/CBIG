#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
#
# Phase 2 -- Euler vs DELSSOME CMA-ES benchmark on the HCP-YA model-inversion split.
#
#     bash CBIG_DELSSOME_group_02_benchmark.sh <pFIC|pMFM|Hopf> <euler|delssome> [seed_nbr]
#
# With a seed number, runs that one repetition. Without, runs all 50 sequentially --
# which takes days. On a cluster, submit one job per seed instead (README.md section 5).
#
# The full matrix is 3 models x 2 arms x 50 repetitions = 300 independent runs. Each is
# 100 CMA-ES epochs of 100 candidates; the best candidate per epoch goes to validation,
# and the best of those to test. Validation and test use Euler integration in both arms
# (time steps in config/HCPYA_CMAES_main_<model>.ini), so the arms differ only in how the
# training search scores candidates.
#
# Overridable: DELSSOME_GROUP_DATA_DIR, DELSSOME_GROUP_OUT_DIR, DELSSOME_GROUP_N_EPOCH.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_group_00_setup_env.sh"

model="${1:-}"
arm="${2:-}"
seed_nbr="${3:-}"

case "${model}" in
    pFIC | pMFM | Hopf) ;;
    *) delssome_group_die "usage: $(basename "$0") <pFIC|pMFM|Hopf> <euler|delssome> [seed_nbr]" ;;
esac
case "${arm}" in
    euler) train_mode="Euler" ;;
    delssome) train_mode="DELSSOME" ;;
    *) delssome_group_die "arm must be 'euler' or 'delssome', got '${arm}'" ;;
esac

if [ -n "${seed_nbr}" ]; then
    seed_nbrs="${seed_nbr}"
else
    seed_nbrs="$(seq 1 "${DELSSOME_GROUP_N_SEED}")"
fi

delssome_group_banner "Phase 2: ${model} ${arm} benchmark" \
    "seeds: $(echo ${seed_nbrs} | tr '\n' ' ')"
delssome_group_activate_env
delssome_group_require_data "HCPYA/DK68"

config="$(delssome_group_render_config "HCPYA_CMAES_main_${model}.ini")"
output_dir="${DELSSOME_GROUP_OUT_DIR}/benchmark/${model}/${arm}"
log_dir="${DELSSOME_GROUP_OUT_DIR}/logs/benchmark/${model}/${arm}"
mkdir -p "${output_dir}" "${log_dir}"

if [ "${arm}" = "delssome" ]; then
    predictor="${DELSSOME_GROUP_OUT_DIR}/predictors/${model}/predictor_model.pth"
    [ -f "${predictor}" ] ||
        delssome_group_die "DELSSOME arm needs the Phase 1 predictor: ${predictor}" \
            "(run: bash CBIG_DELSSOME_group_01_train_predictors.sh ${model})"
fi

for n in ${seed_nbrs}; do
    seed="$(delssome_group_seed_one benchmark.txt \
        "\$1 == \"${model}\" && \$2 == \"${arm}\" && \$3 == ${n}" "${model}/${arm}/${n}")" || exit 1

    # Without --seed the code draws one, retrying with a new seed if the search fails, and
    # saves it in final_state*.pth. Passing --seed sets --trials to 1 (no retry).
    seed_arg=()
    [ -n "${seed}" ] && seed_arg=(--seed "${seed}")

    echo
    echo "--- ${model} ${arm} seed_nbr ${n} (seed ${seed:-drawn by the code}) ---"
    (
        cd "${DELSSOME_GROUP_CODE_DIR}"
        # --num_epochs is explicit: it defaults to 2 for pMFM and Hopf.
        python -u "CBIG_DELSSOME_CMAES_main_${model}.py" \
            --mode train_val_test \
            --config_path "${config}" \
            --input_dir "${DELSSOME_GROUP_DATA_DIR}/HCPYA/DK68" \
            --output_dir "${output_dir}" \
            --num_epochs "${DELSSOME_GROUP_N_EPOCH}" \
            --n_seed 1 --start_seed_nbr "${n}" \
            --train_mode "${train_mode}" \
            "${seed_arg[@]}"
    ) 2>&1 | tee "${log_dir}/seed${n}.log"

    # A CMA-ES run that finds no valid parameter set exits 0 but writes nothing, so check
    # for the result file rather than the exit status.
    [ -f "${output_dir}/test/seed${n}/test_results.pth" ] ||
        delssome_group_die "${model}/${arm}/seed${n} produced no test_results.pth -- see ${log_dir}/seed${n}.log;" \
            "clear its outputs (README.md section 5.1) and run it again"
done
