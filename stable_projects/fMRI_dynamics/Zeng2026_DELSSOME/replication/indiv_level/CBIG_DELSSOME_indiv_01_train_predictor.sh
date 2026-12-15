#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
# Co-authored by Fang Tian
#
# Phase 1 -- train the individual-level DELSSOME cost predictor, then score it.
#
#     bash CBIG_DELSSOME_indiv_01_train_predictor.sh
#
# Trains on the Euler CMA-ES searches of the 12 training datasets: 40 training and 20
# validation participants each, 100 epochs x 100 candidates per participant, i.e. 4,800,000
# training and 2,400,000 validation (parameters, cost) samples. Generating those searches is
# a separate step -- see README.md section 2.2.
#
# By default this trains once with the hyper-parameters in config/published_hparams.json.
# Set DELSSOME_INDIV_N_TRIALS=50 to re-run the paper's hyper-parameter search instead
# (~65 h on one RTX 3090). See README.md section 3.1.
#
# Overridable: DELSSOME_INDIV_N_TRIALS, DELSSOME_INDIV_MAX_EPOCHS, DELSSOME_INDIV_BATCH_SIZE,
# DELSSOME_INDIV_N_SAMPLE_PER_PHASE, DELSSOME_INDIV_TRAIN_DS, DELSSOME_INDIV_PREDICTOR_SEED.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_indiv_00_setup_env.sh"

# Phase 1 trains on the 40/20/20 split, so it reads the data that split's Euler ground truth
# was fitted on: the second data root when there is one (README.md section 2.1).
delssome_indiv_use_split_data

n_trials="${DELSSOME_INDIV_N_TRIALS}"
mode_desc="fixed hyper-parameters (config/published_hparams.json)"
[ "${n_trials}" -gt 0 ] && mode_desc="Optuna sweep, ${n_trials} trials"

delssome_indiv_banner "Phase 1: cost predictor" \
    "${mode_desc}; datasets: $(echo ${DELSSOME_INDIV_TRAIN_DS} | wc -w)"
delssome_indiv_activate_env

# Stop at the first missing input, not after hours of caching. The predictor reads Euler
# search 1 (trial1/seed1).
for ds in ${DELSSOME_INDIV_TRAIN_DS}; do
    delssome_indiv_require_data "${ds}/FC/${DELSSOME_INDIV_ATLAS}" \
        "${ds}/FCD_cdf/${DELSSOME_INDIV_ATLAS}"
    delssome_indiv_require_cmaes \
        "${ds}/${DELSSOME_INDIV_TRAIN_TARGET}/train/sub_list.txt" \
        "${ds}/${DELSSOME_INDIV_TRAIN_TARGET}/val/sub_list.txt" \
        "${ds}/${DELSSOME_INDIV_EULER_TARGET}/train/trial1/seed1"
    [ -f "${DELSSOME_INDIV_CONFIG_DIR}/model/pfic/${DELSSOME_INDIV_ATLAS}/indiv/config_${ds}.ini" ] ||
        delssome_indiv_die "no config for ${ds}: config/model/pfic/${DELSSOME_INDIV_ATLAS}/indiv/config_${ds}.ini"

    # For a dataset in DELSSOME_INDIV_RERUN_DS the Euler directory can exist but be
    # incomplete, and training would go ahead on what is there. Count the participants.
    if delssome_indiv_is_rerun_ds "${ds}"; then
        want="$(cat "${DELSSOME_INDIV_CMAES_DIR}/${ds}/${DELSSOME_INDIV_TRAIN_TARGET}"/{train,val,test}/sub_list.txt \
                2>/dev/null | tr -d '\r' | sed '/^$/d' | sort -u | grep -c . || true)"
        have="$(ls "${DELSSOME_INDIV_CMAES_DIR}/${ds}/${DELSSOME_INDIV_EULER_TARGET}/train/trial1/seed1" \
                2>/dev/null | grep -c . || true)"
        [ "${have}" -ge "${want}" ] && [ "${want}" -gt 0 ] ||
            delssome_indiv_die "${ds} is being re-run and its Euler ground truth is incomplete:" \
                "${have} of ${want} participants have a search. Finish it first --" \
                "bash CBIG_DELSSOME_indiv_euler_ground_truth.sh ${ds} (README.md section 2.2)."
    fi
done

seed="${DELSSOME_INDIV_PREDICTOR_SEED}"

log_dir="${DELSSOME_INDIV_OUT_DIR}/logs"
save_dir="${DELSSOME_INDIV_CMAES_DIR}/all/${DELSSOME_INDIV_TRAIN_TARGET}/train/trial1/seed${seed}"
mkdir -p "${log_dir}" "$(dirname "${DELSSOME_INDIV_CKPT}")"

hparam_args=()
if [ "${n_trials}" -eq 0 ]; then
    hparam_args=(--model-hparams "${DELSSOME_INDIV_CONFIG_DIR}/published_hparams.json")
fi

echo
echo "--- training (${mode_desc}, seed ${seed}) ---"
(
    cd "${DELSSOME_INDIV_CODE_DIR}"
    python -u -m scripts.CBIG_DELSSOME_indiv_predictor_trainer \
        --trial 1 --seed "${seed}" \
        --model-type pfic-indiv-pred-multimodal \
        --max-epochs "${DELSSOME_INDIV_MAX_EPOCHS}" \
        --n-trials "${n_trials}" \
        --batch-size "${DELSSOME_INDIV_BATCH_SIZE}" \
        --num-workers 0 \
        --n-sample-per-phase "${DELSSOME_INDIV_N_SAMPLE_PER_PHASE}" \
        --ds-names ${DELSSOME_INDIV_TRAIN_DS} \
        "${hparam_args[@]}"
) 2>&1 | tee "${log_dir}/01_train_predictor.log"

# Pick the checkpoint with the lowest validation loss; the last one written is not always it.
ckpt="$(cd "${DELSSOME_INDIV_CODE_DIR}" && PYTHONPATH="${DELSSOME_INDIV_CODE_DIR}" python -c \
    "from DELSSOME_indiv.CBIG_dl_train_utils import find_best_checkpoint
print(find_best_checkpoint('${save_dir}') or '')")" || exit 1
[ -n "${ckpt}" ] ||
    delssome_indiv_die "training wrote no checkpoint under ${save_dir} -- see ${log_dir}/01_train_predictor.log"

rsync -a "${ckpt}" "${DELSSOME_INDIV_CKPT}"
echo
echo "Predictor: ${DELSSOME_INDIV_CKPT}"
echo "  (lowest validation loss, copied from ${ckpt})"

echo
echo "--- scoring it on the held-out test participants ---"
(
    cd "${DELSSOME_INDIV_CODE_DIR}"
    python -u -m scripts.CBIG_DELSSOME_indiv_predictor_tester \
        --ckpt-path "${DELSSOME_INDIV_CKPT}" \
        --model-type pfic-indiv-pred-multimodal \
        --trial 1 --seed "${seed}" \
        --batch-size "${DELSSOME_INDIV_BATCH_SIZE}" \
        --num-workers 0 \
        --n-sample-per-phase "${DELSSOME_INDIV_N_SAMPLE_PER_PHASE}" \
        --ds-names ${DELSSOME_INDIV_TRAIN_DS}
) 2>&1 | tee "${log_dir}/01_test_predictor.log"

# The tester writes its per-prediction table into its test-phase run directory.
test_pred="${DELSSOME_INDIV_CMAES_DIR}/all/${DELSSOME_INDIV_TRAIN_TARGET}/test/trial1/seed${seed}/test_pred.csv"
# The tester can exit 0 without writing this file, so check for it.
[ -f "${test_pred}" ] ||
    delssome_indiv_die "the tester wrote no test_pred.csv at ${test_pred}" \
        "-- see ${log_dir}/01_test_predictor.log"

echo
echo "Summarising predictor accuracy..."
python -u "${DELSSOME_INDIV_SCRIPT_DIR}/CBIG_DELSSOME_indiv_check_predictor.py" \
    --test-pred "${test_pred}" \
    --out "${DELSSOME_INDIV_OUT_DIR}/export/predictor.csv"
