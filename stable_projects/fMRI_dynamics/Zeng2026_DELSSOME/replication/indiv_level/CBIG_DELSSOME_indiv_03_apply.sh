#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
# Co-authored by Fang Tian
#
# Phase 3 -- apply DELSSOME CMA-ES to every participant, and collect their E/I ratios.
#
#     bash CBIG_DELSSOME_indiv_03_apply.sh [<dataset> [<sub_id>]]   (default: all 14)
#
# Fits 12,005 participants across 14 datasets, aged 4.5 to 98.4 years. Each is fitted
# exactly as in phase 2 -- one CMA-ES search of
# 100 epochs giving 10,000 candidates, the best 100 re-scored by Euler at dt = 5 ms, the
# single best at dt = 0.5 ms -- and that participant's regional E/I ratios come out of the
# last step.
#
# It iterates apply_indiv_DELSSOME-pfic/train/sub_list.txt, which lists the published cohort
# after each dataset's exclusions. See README.md section 3.3.
#
# ~6,000 CPU hours in the paper, against ~300,000 for the same thing by Euler alone. Run it
# as one cluster job per participant (README.md section 5); a serial run is not practical.
#
# The per-dataset E/I tables are then concatenated into the one table phase 4 fits:
# outputs/apply/gamlss_input.csv.
#
# Naming a participant skips the per-dataset collect, and naming a participant or a dataset
# skips the merge. So after the per-participant jobs are done, run this script once with no
# arguments: every participant prints [skip] and only the tables are rebuilt.
#
# Overridable: DELSSOME_INDIV_N_EPOCH, DELSSOME_INDIV_N_SEED, DELSSOME_INDIV_CKPT.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_indiv_00_setup_env.sh"

only_ds="${1:-}"
only_sub="${2:-}"
datasets="$(delssome_indiv_all_ds)"
if [ -n "${only_ds}" ]; then
    case " $(delssome_indiv_all_ds) " in
        *" ${only_ds} "*) datasets="${only_ds}" ;;
        *) delssome_indiv_die "unknown dataset '${only_ds}'. One of: $(delssome_indiv_all_ds)" ;;
    esac
fi

delssome_indiv_banner "Phase 3: apply to the full cohort" \
    "datasets: ${datasets}${only_sub:+ (participant ${only_sub})}"
delssome_indiv_activate_env

[ -f "${DELSSOME_INDIV_CKPT}" ] ||
    delssome_indiv_die "no predictor at ${DELSSOME_INDIV_CKPT}." \
        "Run phase 1 first, or point DELSSOME_INDIV_CKPT at" \
        "${DELSSOME_ROOT}/pretrained_models/indiv_level/pFIC_DK68_predictor.ckpt to use the released one."

log_dir="${DELSSOME_INDIV_OUT_DIR}/logs/apply"
apply_dir="${DELSSOME_INDIV_OUT_DIR}/apply"
mkdir -p "${log_dir}" "${apply_dir}"

for ds in ${datasets}; do
    list="$(delssome_indiv_sub_list "${ds}" "${DELSSOME_INDIV_APPLY_TARGET}" train)" || exit 1
    subs="$(cat "${list}")"
    [ -n "${only_sub}" ] && subs="${only_sub}"

    echo
    echo "======== ${ds}: $(echo "${subs}" | wc -w) participant(s) ========"
    for sub in ${subs}; do
        result="$(delssome_indiv_best_from_test "${ds}" delssome "${sub}")"
        # Skip participants already fitted, so a partial run can resume.
        if [ -f "${result}" ]; then
            echo "[skip] ${ds}/${sub}: already fitted"
            continue
        fi
        echo "--- ${ds}/${sub} ---"
        delssome_indiv_cmaes_subject "${ds}" "${sub}" delssome "${log_dir}" apply
    done

    # One E/I table per dataset, limited to the participants in sub_list.txt. Whole-dataset
    # runs only: per-participant jobs would all write the same file.
    if [ -n "${only_sub}" ]; then
        echo "--- ${ds}/${only_sub} done; collect skipped (single-participant run) ---"
        continue
    fi
    echo "--- ${ds}: collecting E/I ratios ---"
    (
        cd "${DELSSOME_INDIV_CODE_DIR}"
        python -u -m scripts.CBIG_DELSSOME_indiv_collect_EI \
            --from-pth \
            --sub-list "${list}" \
            --in-dir "$(delssome_indiv_test_dir "${ds}" delssome)" \
            --demogr "${DELSSOME_INDIV_DATA_DIR}/${ds}/demogr/demogr.csv" \
            --out "${apply_dir}/${ds}_gamlss_input.csv"
    ) 2>&1 | tee "${log_dir}/${ds}_collect.log"
done

# The merge needs all 14 datasets; a restricted run would write a partial table for phase 4.
if [ -n "${only_ds}" ] || [ -n "${only_sub}" ]; then
    echo
    echo "Restricted run -- not writing ${apply_dir}/gamlss_input.csv."
    echo "Once all per-participant jobs are done, collect and merge once:"
    echo "  bash ${BASH_SOURCE[0]}"
    echo "Every participant will print [skip]; only the tables are rebuilt."
    exit 0
fi

echo
echo "Concatenating the per-dataset tables..."
python -u "${DELSSOME_INDIV_SCRIPT_DIR}/CBIG_DELSSOME_indiv_merge_ei.py" \
    --in-dir "${apply_dir}" \
    --datasets $(delssome_indiv_all_ds) \
    --out "${apply_dir}/gamlss_input.csv" \
    --summary "${DELSSOME_INDIV_OUT_DIR}/export/ei_summary.csv"
