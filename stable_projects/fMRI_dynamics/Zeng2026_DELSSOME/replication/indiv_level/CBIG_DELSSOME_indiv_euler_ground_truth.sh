#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
# Co-authored by Fang Tian
#
# Generate the Euler CMA-ES ground truth for one dataset -- the input phase 1 trains on.
#
#     bash CBIG_DELSSOME_indiv_euler_ground_truth.sh [<dataset> [<sub_id>]]
#
# About 25 CPU hours per participant: 18,000 for the 720 that trained the published
# predictor. Run it for each dataset you have no ground truth for, or whose inputs changed
# after its ground truth was computed. README.md section 2.2.
#
# It covers the 40 + 20 + 20 participants of the dataset's train, val and test lists, and
# runs the SEARCH stage alone: 100 CMA-ES epochs of 100 candidates at dt = 5 ms, leaving
# param_save_epoch{0..99}.pth per participant. That is what the predictor reads. Only the 20
# test participants are rescored afterwards, by phase 2, over the pool this script leaves
# behind.
#
# Which datasets: DELSSOME_INDIV_RERUN_DS, or the one named on the command line. There is no
# "all": every dataset together is well over 20,000 CPU hours.
#
# Finished participants are skipped, so an interrupted run resumes. On a cluster, submit one
# job per participant, each running
# `bash CBIG_DELSSOME_indiv_euler_ground_truth.sh <dataset> <sub_id>` (README.md section 5).
#
# Overridable: DELSSOME_INDIV_N_EPOCH, DELSSOME_INDIV_N_SEED, DELSSOME_INDIV_RERUN_DS.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_indiv_00_setup_env.sh"

# The ground truth is fitted to the same empirical data as the split it belongs to, which for
# ADNI is not the current release -- README.md section 2.1. Phases 1 and 2, which consume
# this, read that root too; computing it against the other one would put the predictor's
# inputs and its targets on different data.
delssome_indiv_use_split_data

only_ds="${1:-}"
only_sub="${2:-}"

if [ -n "${only_ds}" ]; then
    case " $(delssome_indiv_all_ds) " in
        *" ${only_ds} "*) datasets="${only_ds}" ;;
        *) delssome_indiv_die "unknown dataset '${only_ds}'. One of: $(delssome_indiv_all_ds)" ;;
    esac
else
    datasets="${DELSSOME_INDIV_RERUN_DS}"
    [ -n "${datasets}" ] ||
        delssome_indiv_die "no dataset given, and DELSSOME_INDIV_RERUN_DS is empty." \
            "Name the dataset to generate, or set DELSSOME_INDIV_RERUN_DS -- this step" \
            "costs ~25 CPU hours per participant, so it has no default of 'all'."
fi

delssome_indiv_banner "Euler ground truth (input to phase 1)" \
    "datasets: ${datasets}${only_sub:+ (participant ${only_sub})}"
delssome_indiv_activate_env

log_dir="${DELSSOME_INDIV_OUT_DIR}/logs/euler_ground_truth"
mkdir -p "${log_dir}"

for ds in ${datasets}; do
    # Every participant of the dataset's train, val and test lists; all their searches go
    # to the one train/trial1/seed1/ directory.
    subs=""
    for phase in train val test; do
        # LIFE and TCP are never trained or validated on, so a missing val list is allowed.
        list="${DELSSOME_INDIV_CMAES_DIR}/${ds}/${DELSSOME_INDIV_TRAIN_TARGET}/${phase}/sub_list.txt"
        if [ "${phase}" = "val" ] && [ ! -f "${list}" ]; then
            echo "[note] ${ds} has no val list; out-of-distribution datasets do not have one."
            continue
        fi
        list="$(delssome_indiv_sub_list "${ds}" "${DELSSOME_INDIV_TRAIN_TARGET}" "${phase}")" || exit 1
        subs="${subs} $(cat "${list}")"
    done
    # The three splits are disjoint draws; de-duplicate anyway rather than fit anyone twice.
    subs="$(printf '%s\n' ${subs} | awk '!seen[$0]++')"
    [ -n "${only_sub}" ] && subs="${only_sub}"

    # Fail now, not 25 CPU hours in, if the Euler tree is not writable.
    euler_dir="${DELSSOME_INDIV_CMAES_DIR}/${ds}/${DELSSOME_INDIV_EULER_TARGET}"
    mkdir -p "${euler_dir}/train/trial${DELSSOME_INDIV_EULER_TRIAL}/seed1" 2>/dev/null || true
    [ -w "${euler_dir}" ] ||
        delssome_indiv_die "${ds}'s Euler tree is not writable: ${euler_dir}" \
            "-- replace it with a writable directory before regenerating it" \
            "(see README.md section 2.2)."

    echo
    echo "======== ${ds}: $(echo "${subs}" | wc -w) participant(s) ========"
    for sub in ${subs}; do
        state="$(delssome_indiv_search_state "${ds}" euler "${sub}")"
        # Skip participants already searched, so an interrupted run resumes.
        if [ -f "${state}" ]; then
            echo "[skip] ${ds}/${sub}: search already done"
            continue
        fi
        echo "--- ${ds}/${sub}: Euler search (~25 CPU hours) ---"
        delssome_indiv_cmaes_subject "${ds}" "${sub}" euler "${log_dir}" benchmark search
    done
done

echo
echo "Done. Once every participant has a search, train the predictor:"
echo "  bash ${DELSSOME_INDIV_DIR}/CBIG_DELSSOME_indiv_run.sh 01"
