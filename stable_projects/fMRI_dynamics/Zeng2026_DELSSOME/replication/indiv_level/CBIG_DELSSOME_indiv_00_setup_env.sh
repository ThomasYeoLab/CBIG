#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
# Co-authored by Fang Tian
#
# Shared environment and helpers for the individual-level replication. SOURCED, not executed:
#
#     source CBIG_DELSSOME_indiv_00_setup_env.sh
#
# Override any DELSSOME_INDIV_* variable by exporting it beforehand.

# --- Locations ----------------------------------------------------------------------
DELSSOME_INDIV_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DELSSOME_INDIV_DIR
export DELSSOME_ROOT="$(cd "${DELSSOME_INDIV_DIR}/../.." && pwd)"

# Cohort data: per-participant FC / FCD CDF / demographics. See README.md section 2.
export DELSSOME_INDIV_DATA_DIR="${DELSSOME_INDIV_DATA_DIR:-${DELSSOME_INDIV_DIR}/data}"
# Optional: the same layout again, holding the data release the 40/20/20 split and its Euler
# ground truth were fitted on, when that differs from the one phase 3 is applied to (in the
# paper, ADNI-2 vs ADNI-3). Phases 1 and 2 read it when it exists; phase 3 always reads the
# root above. Leave it absent otherwise. See README.md section 2.1.
export DELSSOME_INDIV_SPLIT_DATA_DIR="${DELSSOME_INDIV_SPLIT_DATA_DIR:-${DELSSOME_INDIV_DIR}/data_published_split}"
# The CMA-ES tree. The Euler ground truth goes IN here (README.md section 2); the DELSSOME
# runs come OUT here.
export DELSSOME_INDIV_CMAES_DIR="${DELSSOME_INDIV_CMAES_DIR:-${DELSSOME_INDIV_DIR}/cmaes}"
# Exports, report, job logs and the copied predictor. Safe to delete and re-run.
export DELSSOME_INDIV_OUT_DIR="${DELSSOME_INDIV_OUT_DIR:-${DELSSOME_INDIV_DIR}/outputs}"
export DELSSOME_INDIV_CONFIG_DIR="${DELSSOME_INDIV_DIR}/config"
# Optional tables of recorded per-participant seeds; see DELSSOME_INDIV_REPLAY_SEEDS below.
export DELSSOME_INDIV_SEED_DIR="${DELSSOME_INDIV_CONFIG_DIR}/seeds"
export DELSSOME_INDIV_SCRIPT_DIR="${DELSSOME_INDIV_DIR}/scripts"
# The individual-level entry points are run as `python -m scripts.<name>`, which only
# resolves with this as the working directory.
export DELSSOME_INDIV_CODE_DIR="${DELSSOME_ROOT}/indiv_level"

export DELSSOME_INDIV_CONDA_ENV="${DELSSOME_INDIV_CONDA_ENV:-CBIG_DELSSOME_indiv}"

# --- What DELSSOME_indiv/CBIG_constants.py reads ------------------------------------
# The individual-level code finds its inputs and outputs through these variables.
export DELSSOME_PROJECT_DIR="${DELSSOME_INDIV_CODE_DIR}"
export DELSSOME_DATA_DIR="${DELSSOME_INDIV_DATA_DIR}"
export DELSSOME_LOG_DIR="${DELSSOME_INDIV_CMAES_DIR}"
export DELSSOME_CONFIG_DIR="${DELSSOME_INDIV_CONFIG_DIR}"
# Phase 1's cache of training samples: ~24 GiB for the 12-dataset run, so keep it off a
# small disk. It is reused whenever the dataset list and split sizes match, so delete it
# after changing any input (FC, FCD, splits, Euler searches).
export DELSSOME_TMP_DIR="${DELSSOME_TMP_DIR:-${DELSSOME_INDIV_OUT_DIR}/tmp}"

# So this suite's own scripts/ can import DELSSOME_indiv.
export PYTHONPATH="${DELSSOME_INDIV_CODE_DIR}:${PYTHONPATH:-}"

# --- Experiment constants (paper Methods; see README.md section 3) -------------------
# The 12 datasets the cost predictor is trained, validated and tested on. Passed to the
# trainer and tester as --ds-names; the order sets each dataset's index in test_pred.csv.
export DELSSOME_INDIV_TRAIN_DS="${DELSSOME_INDIV_TRAIN_DS:-ABCD GUSTO devCCNP PNC HCP-D \
HCP-YA HCP-A eNKI SINGER SG70 MACC ADNI}"
# The two out-of-distribution datasets the trained predictor is applied to without tuning.
export DELSSOME_INDIV_OOD_DS="${DELSSOME_INDIV_OOD_DS:-LIFE TCP}"

export DELSSOME_INDIV_ATLAS="${DELSSOME_INDIV_ATLAS:-DK68}"
export DELSSOME_INDIV_N_EPOCH="${DELSSOME_INDIV_N_EPOCH:-100}"      # CMA-ES epochs per subject
# CMA-ES searches per participant. The paper ran 1 (100 epochs x 100 candidates = 10,000).
# N > 1 merges N searches before validation, in phases 2 and 3, and costs N times more.
# Phase 1 always trains on search 1.
export DELSSOME_INDIV_N_SEED="${DELSSOME_INDIV_N_SEED:-1}"
# 20 per dataset, which is what Fig. 4a's colored dots average over and what fixes the
# per-dataset paired test at d.f. = 19 (Supplementary Fig. 8).
export DELSSOME_INDIV_N_TEST_SUB="${DELSSOME_INDIV_N_TEST_SUB:-20}"

# Predictor training. n_trials 0 means "train once with config/published_hparams.json";
# set DELSSOME_INDIV_N_TRIALS=50 to re-run the paper's Optuna sweep instead (README 3.1).
export DELSSOME_INDIV_N_TRIALS="${DELSSOME_INDIV_N_TRIALS:-0}"
export DELSSOME_INDIV_MAX_EPOCHS="${DELSSOME_INDIV_MAX_EPOCHS:-15}"
export DELSSOME_INDIV_BATCH_SIZE="${DELSSOME_INDIV_BATCH_SIZE:-2048}"
export DELSSOME_INDIV_N_SAMPLE_PER_PHASE="${DELSSOME_INDIV_N_SAMPLE_PER_PHASE:-train40_val20_test20}"
# Lightning's global seed, Optuna's sampler seed and the seed<N> log-folder index.
export DELSSOME_INDIV_PREDICTOR_SEED="${DELSSOME_INDIV_PREDICTOR_SEED:-1}"

# Log-folder targets. Euler is trial1, the DELSSOME apply arm is trial2, so the two never
# overwrite each other. These strings must match ENGINE_TO_TARGET in
# indiv_level/scripts/CBIG_DELSSOME_indiv_cmaes.py.
export DELSSOME_INDIV_EULER_TARGET="indiv_Euler-pfic"
export DELSSOME_INDIV_APPLY_TARGET="apply_indiv_DELSSOME-pfic"
export DELSSOME_INDIV_TRAIN_TARGET="train_indiv_DELSSOME-pfic"
export DELSSOME_INDIV_EULER_TRIAL=1
export DELSSOME_INDIV_APPLY_TRIAL=2

# Where phase 1 leaves the predictor for phases 2 and 3 to pick up.
export DELSSOME_INDIV_CKPT="${DELSSOME_INDIV_CKPT:-${DELSSOME_INDIV_OUT_DIR}/predictor/pFIC_DK68_predictor.ckpt}"

# Marks a seed-table row whose seed is not recorded; that fit draws its own.
export DELSSOME_INDIV_SEED_MISSING='-'

# Every CMA-ES fit draws its own seeds and saves them in its checkpoints. If seed tables
# keyed by participant ID exist (config/seeds/benchmark.txt, config/seeds/apply/<ds>.txt),
# a fit with a recorded seed reuses it instead; set this to 0 to ignore them.
export DELSSOME_INDIV_REPLAY_SEEDS="${DELSSOME_INDIV_REPLAY_SEEDS:-1}"

# Datasets whose Euler ground truth you generate (README.md section 2.2), space separated:
# every dataset you have no Euler ground truth for, plus any whose inputs changed after it
# was computed. Empty by default: every dataset's ground truth is read from
# DELSSOME_INDIV_CMAES_DIR. For each dataset named here:
#   * the euler step generates its searches (~25 CPU hours per participant), before phase 1;
#   * phase 1 refuses to start until every participant of its split has a search;
#   * phase 2 computes its Euler arm instead of reading it, so its Euler tree must be
#     writable, and runs one job per participant (README.md section 5).
# Export it for every phase, not only the euler step.
export DELSSOME_INDIV_RERUN_DS="${DELSSOME_INDIV_RERUN_DS:-}"

# --- Helpers ------------------------------------------------------------------------

# delssome_indiv_die <message...>
delssome_indiv_die() {
    echo "[error] $*" >&2
    exit 1
}

# delssome_indiv_all_ds -- the 14 datasets, training ones first.
delssome_indiv_all_ds() {
    echo "${DELSSOME_INDIV_TRAIN_DS} ${DELSSOME_INDIV_OOD_DS}"
}

# delssome_indiv_is_rerun_ds <ds> -- true when this dataset is named in
# DELSSOME_INDIV_RERUN_DS, i.e. is being re-run from scratch rather than read from disk.
delssome_indiv_is_rerun_ds() {
    case " ${DELSSOME_INDIV_RERUN_DS} " in
        *" $1 "*) return 0 ;;
        *) return 1 ;;
    esac
}

# delssome_indiv_activate_env -- enter the pinned conda environment. This one, unlike the
# group-level env, also provides Rscript + gamlss, which phase 4 needs.
delssome_indiv_activate_env() {
    if [ "${CONDA_DEFAULT_ENV:-}" = "${DELSSOME_INDIV_CONDA_ENV}" ]; then
        return 0
    fi
    source activate "${DELSSOME_INDIV_CONDA_ENV}" 2>/dev/null ||
        delssome_indiv_die "cannot activate conda env '${DELSSOME_INDIV_CONDA_ENV}'." \
            "Create it with: conda env create -f ${DELSSOME_ROOT}/indiv_level/environment.yml"
}

# delssome_indiv_use_split_data -- read the cohort data from the second data root, the
# release the 40/20/20 split was fitted on, when it exists. Phases 1 and 2 call it; phase 3
# stays on DELSSOME_INDIV_DATA_DIR. The switch is whole-root, because
# DELSSOME_indiv/CBIG_constants.py resolves one DATA_DIR. README.md section 2.1.
delssome_indiv_use_split_data() {
    if [ -d "${DELSSOME_INDIV_SPLIT_DATA_DIR}" ]; then
        export DELSSOME_INDIV_DATA_DIR="${DELSSOME_INDIV_SPLIT_DATA_DIR}"
        export DELSSOME_DATA_DIR="${DELSSOME_INDIV_DATA_DIR}"
    else
        echo "[note] no second data root at ${DELSSOME_INDIV_SPLIT_DATA_DIR};"
        echo "       reading the 40/20/20 split's data from ${DELSSOME_INDIV_DATA_DIR}"
        echo "       (README.md section 2.1)."
    fi
}

# delssome_indiv_require_data <relative path...> -- fail early, with the layout hint, rather
# than letting a phase run for hours against a half-populated data root.
delssome_indiv_require_data() {
    local rel
    for rel in "$@"; do
        if [ ! -e "${DELSSOME_INDIV_DATA_DIR}/${rel}" ]; then
            delssome_indiv_die "missing input: \$DELSSOME_INDIV_DATA_DIR/${rel}" \
                "(DELSSOME_INDIV_DATA_DIR=${DELSSOME_INDIV_DATA_DIR}; see README.md section 2)"
        fi
    done
}

# delssome_indiv_require_cmaes <relative path...> -- same, for the CMA-ES tree.
delssome_indiv_require_cmaes() {
    local rel
    for rel in "$@"; do
        if [ ! -e "${DELSSOME_INDIV_CMAES_DIR}/${rel}" ]; then
            delssome_indiv_die "missing input: \$DELSSOME_INDIV_CMAES_DIR/${rel}" \
                "(DELSSOME_INDIV_CMAES_DIR=${DELSSOME_INDIV_CMAES_DIR}; see README.md section 2)"
        fi
    done
}

# delssome_indiv_sub_list <ds> <target> <phase> -- echo the path of a participant list,
# stopping if it is absent. Participant IDs are never shipped (every cohort is under a Data
# Use Agreement), so you draw these lists yourself.
delssome_indiv_sub_list() {
    local ds="$1" target="$2" phase="$3"
    local path="${DELSSOME_INDIV_CMAES_DIR}/${ds}/${target}/${phase}/sub_list.txt"
    [ -f "${path}" ] || delssome_indiv_die "no participant list: ${path}" \
        "(README.md section 4 for the 40/20/20 split, section 3.3 for the phase-3 list)"
    echo "${path}"
}

# delssome_indiv_seed <seed file> <awk condition> -- echo the matching seed column,
# space-separated when several rows match. Rows whose seed is the missing sentinel are
# echoed as-is; callers decide what to do with them.
delssome_indiv_seed() {
    local file="${DELSSOME_INDIV_SEED_DIR}/$1"
    local condition="$2"
    [ -f "${file}" ] || delssome_indiv_die "seed file not found: ${file}"
    awk "/^[[:space:]]*#/ {next} ${condition} {printf \"%s \", \$NF}" "${file}"
}

# delssome_indiv_seed_opt <seed file> <awk condition> -- echo the matching seed, or nothing
# if no row matches or the seed is '-'. Several matches is an error.
delssome_indiv_seed_opt() {
    local file="$1" condition="$2"
    local matches
    matches="$(delssome_indiv_seed "${file}" "${condition}")" || exit 1
    # shellcheck disable=SC2086  # deliberate word splitting to count the matches
    set -- ${matches}
    case "$#" in
        0) return 0 ;;
        1) [ "$1" = "${DELSSOME_INDIV_SEED_MISSING}" ] || echo "$1" ;;
        *) delssome_indiv_die "expected at most one seed in config/seeds/${file} for" \
               "'${condition}', found $#: $* -- each run takes exactly one seed; remove" \
               "the duplicate rows." ;;
    esac
}

# delssome_indiv_run_seed <kind> <ds> <arm> <sub_id> <stage> <idx> -- echo the recorded
# seed of one run, or nothing if there is none (or replay is off, or the table is absent).
# Callers pass --seed only when it is non-empty.
#
# <kind> is `benchmark` (phase 2) or `apply` (phase 3), not a filename. Phase 3's seeds are
# one file per dataset -- apply/<ds>.txt -- so this resolves the path from the dataset.
#
# Column layouts, which the awk conditions below index positionally:
#   benchmark.txt   dataset arm sub_id stage idx seed
#   apply/<ds>.txt  dataset     sub_id stage idx seed
delssome_indiv_run_seed() {
    local kind="$1" ds="$2" arm="$3" sub="$4" stage="$5" idx="$6"
    [ "${DELSSOME_INDIV_REPLAY_SEEDS}" = "1" ] || return 0
    # Datasets in DELSSOME_INDIV_RERUN_DS always draw fresh seeds.
    delssome_indiv_is_rerun_ds "${ds}" && return 0
    case "${kind}" in
        benchmark)
            [ -f "${DELSSOME_INDIV_SEED_DIR}/benchmark.txt" ] || return 0
            delssome_indiv_seed_opt "benchmark.txt" \
                "\$1==\"${ds}\" && \$2==\"${arm}\" && \$3==\"${sub}\" && \$4==\"${stage}\" && \$5==\"${idx}\"" ;;
        apply)
            [ -f "${DELSSOME_INDIV_SEED_DIR}/apply/${ds}.txt" ] || return 0
            delssome_indiv_seed_opt "apply/${ds}.txt" \
                "\$1==\"${ds}\" && \$2==\"${sub}\" && \$3==\"${stage}\" && \$4==\"${idx}\"" ;;
        *) delssome_indiv_die "unknown seed table kind '${kind}' (benchmark|apply)" ;;
    esac
}

# delssome_indiv_cmaes_subject <ds> <sub_id> <engine> <log_dir> [seed table] -- fit one
# participant.
#
# DELSSOME_INDIV_N_SEED CMA-ES searches, then validation and test over their candidates,
# both scored by Euler integration whichever engine ran the search. Used by phases 2 and 3
# (seed table `benchmark` or `apply`) and by the euler step. The sixth argument selects the
# stages:
#
#   all       search, then val and test        (default; phases 2 and 3)
#   search    the CMA-ES search alone          (the dumps phase 1 trains on)
#   rescore   val and test over an existing search pool
delssome_indiv_cmaes_subject() {
    local ds="$1" sub="$2" engine="$3" log_dir="$4" seed_table="${5:-benchmark}"
    local stages="${6:-all}"
    local trial seed_idx stage ckpt_arg=() seed seed_arg
    case "${stages}" in
        all | search | rescore) ;;
        *) delssome_indiv_die "unknown stage selection '${stages}' (all|search|rescore)" ;;
    esac

    case "${engine}" in
        euler)    trial="${DELSSOME_INDIV_EULER_TRIAL}" ;;
        delssome) trial="${DELSSOME_INDIV_APPLY_TRIAL}"
                  ckpt_arg=(--delssome-ckpt "${DELSSOME_INDIV_CKPT}") ;;
        *) delssome_indiv_die "unknown engine '${engine}' (euler|delssome)" ;;
    esac
    mkdir -p "${log_dir}/${ds}"

    for seed_idx in $(seq 1 "${DELSSOME_INDIV_N_SEED}"); do
        [ "${stages}" = "rescore" ] && break
        seed_arg=()
        seed="$(delssome_indiv_run_seed "${seed_table}" "${ds}" "${engine}" "${sub}" \
            search "${seed_idx}")" || exit 1
        [ -n "${seed}" ] && seed_arg=(--seed "${seed}")
        (
            cd "${DELSSOME_INDIV_CODE_DIR}"
            python -u -m scripts.CBIG_DELSSOME_indiv_cmaes \
                --ds-name "${ds}" --sub-id "${sub}" \
                --engine "${engine}" --mode train \
                --trial "${trial}" --seed-idx "${seed_idx}" \
                --atlas "${DELSSOME_INDIV_ATLAS}" \
                --num-epochs "${DELSSOME_INDIV_N_EPOCH}" \
                "${seed_arg[@]}" "${ckpt_arg[@]}"
        ) 2>&1 | tee "${log_dir}/${ds}/${sub}_${engine}_seed${seed_idx}.log"
    done

    for stage in val test; do
        [ "${stages}" = "search" ] && break
        seed_arg=()
        seed="$(delssome_indiv_run_seed "${seed_table}" "${ds}" "${engine}" "${sub}" \
            "${stage}" "${DELSSOME_INDIV_N_SEED}")" || exit 1
        [ -n "${seed}" ] && seed_arg=(--seed "${seed}")
        (
            cd "${DELSSOME_INDIV_CODE_DIR}"
            python -u -m scripts.CBIG_DELSSOME_indiv_cmaes \
                --ds-name "${ds}" --sub-id "${sub}" \
                --engine "${engine}" --mode "${stage}" \
                --trial "${trial}" --seed-idx 1 \
                --atlas "${DELSSOME_INDIV_ATLAS}" \
                "${seed_arg[@]}" \
                --agg-seeds-num "${DELSSOME_INDIV_N_SEED}"
        ) 2>&1 | tee -a "${log_dir}/${ds}/${sub}_${engine}_agg.log"
    done

    # A CMA-ES run that finds no valid parameter set can still exit 0, so check for the
    # file the next phase needs rather than the exit status: the search state after a
    # search-only run, otherwise the test-stage result.
    local out
    if [ "${stages}" = "search" ]; then
        out="$(delssome_indiv_search_state "${ds}" "${engine}" "${sub}")"
        [ -f "${out}" ] ||
            delssome_indiv_die "${ds}/${sub} (${engine}) produced no final_state.pth at ${out}" \
                "-- see ${log_dir}/${ds}/${sub}_${engine}_seed1.log"
    else
        out="$(delssome_indiv_best_from_test "${ds}" "${engine}" "${sub}")"
        [ -f "${out}" ] ||
            delssome_indiv_die "${ds}/${sub} (${engine}) produced no best_from_test.pth at ${out}" \
                "-- see ${log_dir}/${ds}/${sub}_${engine}_agg.log"
    fi
}

# delssome_indiv_search_state <ds> <engine> <sub_id> [seed_idx] -- where one participant's
# CMA-ES search leaves its final state, next to the per-epoch files the cost predictor
# trains on. Its presence means the participant's search is done.
delssome_indiv_search_state() {
    local ds="$1" engine="$2" sub="$3" seed_idx="${4:-1}" target trial
    if [ "${engine}" = "euler" ]; then
        target="${DELSSOME_INDIV_EULER_TARGET}"; trial="${DELSSOME_INDIV_EULER_TRIAL}"
    else
        target="${DELSSOME_INDIV_APPLY_TARGET}"; trial="${DELSSOME_INDIV_APPLY_TRIAL}"
    fi
    echo "${DELSSOME_INDIV_CMAES_DIR}/${ds}/${target}/train/trial${trial}/seed${seed_idx}/${sub}/final_state.pth"
}

# delssome_indiv_test_dir <ds> <engine> -- the folder holding the test-stage results,
# one sub-folder per participant.
delssome_indiv_test_dir() {
    local ds="$1" engine="$2" target trial
    if [ "${engine}" = "euler" ]; then
        target="${DELSSOME_INDIV_EULER_TARGET}"; trial="${DELSSOME_INDIV_EULER_TRIAL}"
    else
        target="${DELSSOME_INDIV_APPLY_TARGET}"; trial="${DELSSOME_INDIV_APPLY_TRIAL}"
    fi
    echo "${DELSSOME_INDIV_CMAES_DIR}/${ds}/${target}/test/trial${trial}/seed_seed1_to_seed${DELSSOME_INDIV_N_SEED}"
}

# delssome_indiv_best_from_test <ds> <engine> <sub_id> -- where one participant's
# test-stage result lands.
delssome_indiv_best_from_test() {
    local ds="$1" engine="$2" sub="$3"
    echo "$(delssome_indiv_test_dir "${ds}" "${engine}")/${sub}/best_from_test.pth"
}

# delssome_indiv_banner <phase> <detail...>
delssome_indiv_banner() {
    local phase="$1"
    shift
    echo "==================================================================="
    echo "DELSSOME individual-level replication -- ${phase}"
    echo "  $*"
    echo "  data:    ${DELSSOME_INDIV_DATA_DIR}"
    echo "  cmaes:   ${DELSSOME_INDIV_CMAES_DIR}"
    echo "  outputs: ${DELSSOME_INDIV_OUT_DIR}"
    echo "==================================================================="
}
