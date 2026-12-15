#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
# Co-authored by Fang Tian
#
# Phase 2 -- Euler vs DELSSOME CMA-ES on the held-out test participants (paper Fig. 4,
# with the per-dataset panels in Supplementary Fig. 8).
#
#     bash CBIG_DELSSOME_indiv_02_benchmark.sh [<dataset> [<sub_id>]]   (default: all 14)
#
# For each of the 12 training datasets and the 2 out-of-distribution ones, the 20 test
# participants are re-fitted with DELSSOME CMA-ES: ONE search of 100 epochs producing 10,000
# candidate parameter sets, of which the top 100 are re-scored by Euler integration at
# dt = 5 ms and the single best at dt = 0.5 ms. Validation and test are Euler-scored in
# both arms, so the arms are comparable.
#
# The Euler arm is read from indiv_Euler-pfic/ (README.md section 2), or computed here for
# datasets in DELSSOME_INDIV_RERUN_DS (all 14 with DELSSOME_INDIV_RUN_EULER_ARM=1). If the
# search already exists, only the val + test rescoring runs, which takes minutes.
#
# The check at the end covers a whole dataset, so a single-participant run skips it. Run
# the dataset once with no participant argument after its per-participant jobs are done.
#
# The published claim: DELSSOME reaches a cost no worse than Euler. Across the 12
# datasets the paired t-test gives P = 0.892 (df = 11); within the out-of-distribution
# datasets, P = 0.196 (LIFE) and P = 0.567 (TCP), df = 19 each.
#
# Overridable: DELSSOME_INDIV_N_EPOCH, DELSSOME_INDIV_N_SEED, DELSSOME_INDIV_RUN_EULER_ARM.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_indiv_00_setup_env.sh"

# Phase 2 scores the split's test participants against an Euler arm computed on the data
# that split was fitted on, so it reads the same root phase 1 did. Reading another release
# would put the two arms on different FC -- see README.md section 2.1.
delssome_indiv_use_split_data

only_ds="${1:-}"
only_sub="${2:-}"
datasets="$(delssome_indiv_all_ds)"
if [ -n "${only_ds}" ]; then
    case " $(delssome_indiv_all_ds) " in
        *" ${only_ds} "*) datasets="${only_ds}" ;;
        *) delssome_indiv_die "unknown dataset '${only_ds}'. One of: $(delssome_indiv_all_ds)" ;;
    esac
fi

delssome_indiv_banner "Phase 2: Euler vs DELSSOME benchmark" \
    "datasets: ${datasets}${only_sub:+ (participant ${only_sub})}"
delssome_indiv_activate_env

[ -f "${DELSSOME_INDIV_CKPT}" ] ||
    delssome_indiv_die "no predictor at ${DELSSOME_INDIV_CKPT}." \
        "Run phase 1 first, or point DELSSOME_INDIV_CKPT at" \
        "${DELSSOME_ROOT}/pretrained_models/indiv_level/pFIC_DK68_predictor.ckpt to use the released one."

log_dir="${DELSSOME_INDIV_OUT_DIR}/logs/benchmark"
mkdir -p "${log_dir}"

for ds in ${datasets}; do
    list="$(delssome_indiv_sub_list "${ds}" "${DELSSOME_INDIV_TRAIN_TARGET}" test)" || exit 1
    subs="$(cat "${list}")"
    [ -n "${only_sub}" ] && subs="${only_sub}"

    n="$(echo "${subs}" | wc -w)"
    echo
    echo "======== ${ds}: ${n} test participant(s) ========"
    if [ -z "${only_sub}" ] && [ "${n}" -ne "${DELSSOME_INDIV_N_TEST_SUB}" ]; then
        echo "[warn] ${ds} test split has ${n} participants, not ${DELSSOME_INDIV_N_TEST_SUB}."
        echo "       The paper's per-dataset t-tests have df = $((DELSSOME_INDIV_N_TEST_SUB - 1))."
    fi

    # Compute this dataset's Euler arm, or read it from disk.
    run_euler=0
    if [ "${DELSSOME_INDIV_RUN_EULER_ARM:-0}" = "1" ] || delssome_indiv_is_rerun_ds "${ds}"; then
        run_euler=1
        echo "[note] ${ds}: recomputing the Euler arm rather than reading it from disk."
    fi

    for sub in ${subs}; do
        # Skip participants already fitted. A test participant's DELSSOME fit is also their
        # phase-3 result. Delete it to force a refit (README.md section 5.1).
        if [ -f "$(delssome_indiv_best_from_test "${ds}" delssome "${sub}")" ]; then
            echo "[skip] ${ds}/${sub}: DELSSOME arm already fitted"
        else
            echo "--- ${ds}/${sub}: DELSSOME arm ---"
            delssome_indiv_cmaes_subject "${ds}" "${sub}" delssome "${log_dir}"
        fi
        if [ "${run_euler}" = "1" ]; then
            if [ -f "$(delssome_indiv_best_from_test "${ds}" euler "${sub}")" ]; then
                echo "[skip] ${ds}/${sub}: Euler arm already fitted"
            elif [ -f "$(delssome_indiv_search_state "${ds}" euler "${sub}")" ]; then
                # The search is the expensive half and it is already on disk, so score its
                # candidate pool instead of drawing a second one.
                echo "--- ${ds}/${sub}: Euler arm (rescoring the existing search) ---"
                delssome_indiv_cmaes_subject "${ds}" "${sub}" euler "${log_dir}" benchmark rescore
            else
                echo "--- ${ds}/${sub}: Euler arm (searching and rescoring; ~25 CPU hours) ---"
                delssome_indiv_cmaes_subject "${ds}" "${sub}" euler "${log_dir}"
            fi
        else
            # Fail here rather than in the export: a missing Euler arm makes the whole
            # comparison meaningless, and it is an input problem, not a run problem.
            euler_result="$(delssome_indiv_best_from_test "${ds}" euler "${sub}")"
            [ -f "${euler_result}" ] ||
                delssome_indiv_die "no Euler result for ${ds}/${sub}:" \
                    "${euler_result} (see README.md section 2; add ${ds} to" \
                    "DELSSOME_INDIV_RERUN_DS, or set DELSSOME_INDIV_RUN_EULER_ARM=1," \
                    "to regenerate it here)"
        fi
    done
done

# A single-participant run is a cluster job; skip the dataset-wide check so the jobs do not
# overwrite each other's exports.
if [ -n "${only_sub}" ]; then
    echo
    echo "Single-participant run -- the paired check is skipped."
    echo "Once ${only_ds}'s participants are done, check the dataset with:"
    echo "  bash ${BASH_SOURCE[0]} ${only_ds}"
    exit 0
fi

echo
echo "Testing the published claim (Fig. 4, Supplementary Fig. 8)..."
python -u "${DELSSOME_INDIV_SCRIPT_DIR}/CBIG_DELSSOME_indiv_check_benchmark.py" \
    --cmaes-dir "${DELSSOME_INDIV_CMAES_DIR}" \
    --datasets ${datasets} \
    --train-datasets ${DELSSOME_INDIV_TRAIN_DS} \
    --n-seed "${DELSSOME_INDIV_N_SEED}" \
    --out-dir "${DELSSOME_INDIV_OUT_DIR}/export"
