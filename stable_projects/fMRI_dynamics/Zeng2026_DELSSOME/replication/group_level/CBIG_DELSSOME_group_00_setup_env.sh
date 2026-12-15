#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
#
# Shared environment and helpers for the group-level replication. SOURCED, not executed:
#
#     source CBIG_DELSSOME_group_00_setup_env.sh
#
# Override any DELSSOME_GROUP_* variable by exporting it beforehand.

# --- Locations ----------------------------------------------------------------------
DELSSOME_GROUP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export DELSSOME_GROUP_DIR
export DELSSOME_ROOT="$(cd "${DELSSOME_GROUP_DIR}/../.." && pwd)"

# Cohort data. See README.md section 2 for the layout this must follow.
export DELSSOME_GROUP_DATA_DIR="${DELSSOME_GROUP_DATA_DIR:-${DELSSOME_GROUP_DIR}/data}"
# Everything this suite writes. Safe to delete and re-run.
export DELSSOME_GROUP_OUT_DIR="${DELSSOME_GROUP_OUT_DIR:-${DELSSOME_GROUP_DIR}/outputs}"
export DELSSOME_GROUP_CONFIG_DIR="${DELSSOME_GROUP_DIR}/config"
# Optional tables of recorded seeds, one per phase. A run with a recorded seed passes it as
# --seed; any other run lets the code draw its own, which is saved with the results.
export DELSSOME_GROUP_SEED_DIR="${DELSSOME_GROUP_CONFIG_DIR}/seeds"
export DELSSOME_GROUP_SCRIPT_DIR="${DELSSOME_GROUP_DIR}/scripts"
# The group-level Python entry points must be run from this folder.
export DELSSOME_GROUP_CODE_DIR="${DELSSOME_ROOT}/group_level"

export DELSSOME_GROUP_CONDA_ENV="${DELSSOME_GROUP_CONDA_ENV:-CBIG_DELSSOME}"

# --- Experiment constants (paper Methods; see README.md section 3) -------------------
export DELSSOME_GROUP_N_SEED="${DELSSOME_GROUP_N_SEED:-50}"        # benchmark repetitions
export DELSSOME_GROUP_N_EPOCH="${DELSSOME_GROUP_N_EPOCH:-100}"     # benchmark CMA-ES epochs
export DELSSOME_GROUP_PNC_N_GROUP="${DELSSOME_GROUP_PNC_N_GROUP:-29}"
export DELSSOME_GROUP_PNC_N_SEED="${DELSSOME_GROUP_PNC_N_SEED:-5}" # -> 5 x 50 = 250 candidates
export DELSSOME_GROUP_PNC_N_EPOCH="${DELSSOME_GROUP_PNC_N_EPOCH:-50}"

# Marks a seed-table row whose seed is not recorded; that run draws its own.
export DELSSOME_GROUP_SEED_MISSING='-'

# --- Helpers ------------------------------------------------------------------------

# delssome_group_die <message...>
delssome_group_die() {
    echo "[error] $*" >&2
    exit 1
}

# delssome_group_activate_env -- enter the pinned conda environment.
delssome_group_activate_env() {
    if [ "${CONDA_DEFAULT_ENV:-}" = "${DELSSOME_GROUP_CONDA_ENV}" ]; then
        return 0
    fi
    source activate "${DELSSOME_GROUP_CONDA_ENV}" 2>/dev/null ||
        delssome_group_die "cannot activate conda env '${DELSSOME_GROUP_CONDA_ENV}'." \
            "Create it with: conda env create -f ${DELSSOME_ROOT}/replication/config/CBIG_DELSSOME_python_env.yml"
}

# delssome_group_require_data <relative path...> -- fail early, with the layout hint,
# rather than letting a phase run for hours against a half-populated data root.
delssome_group_require_data() {
    local rel
    for rel in "$@"; do
        if [ ! -e "${DELSSOME_GROUP_DATA_DIR}/${rel}" ]; then
            delssome_group_die "missing input: \$DELSSOME_GROUP_DATA_DIR/${rel}" \
                "(DELSSOME_GROUP_DATA_DIR=${DELSSOME_GROUP_DATA_DIR}; see README.md section 2)"
        fi
    done
}

# delssome_group_render_config <config name> -- substitute the @DATA_DIR@ /
# @OUTPUT_DIR@ tokens in config/<name> and echo the path of the rendered copy. The
# rendered file is kept next to the results so every run records the config it used.
delssome_group_render_config() {
    local name="$1"
    local src="${DELSSOME_GROUP_CONFIG_DIR}/${name}"
    local dst_dir="${DELSSOME_GROUP_OUT_DIR}/config"
    local dst="${dst_dir}/${name}"
    [ -f "${src}" ] || delssome_group_die "config not found: ${src}"
    mkdir -p "${dst_dir}"
    sed -e "s|@DATA_DIR@|${DELSSOME_GROUP_DATA_DIR}|g" \
        -e "s|@OUTPUT_DIR@|${DELSSOME_GROUP_OUT_DIR}|g" "${src}" > "${dst}"
    echo "${dst}"
}

# delssome_group_seed <seed file> <awk condition> -- echo the matching seed column,
# space-separated when several rows match, or nothing when the table does not exist. Rows
# whose seed is the missing sentinel are echoed as-is; callers decide what to do with them.
# Use this when a run legitimately takes several seeds (Phase 3 passes five per age group);
# use delssome_group_seed_one otherwise.
delssome_group_seed() {
    local file="${DELSSOME_GROUP_SEED_DIR}/$1"
    local condition="$2"
    [ -f "${file}" ] || return 0
    awk "/^[[:space:]]*#/ {next} ${condition} {printf \"%s \", \$NF}" "${file}"
}

# delssome_group_seed_one <seed file> <awk condition> <description> -- echo the recorded
# seed of one run, or nothing when there is none (no table, or a '-' row). Stop if the
# table exists but has no row, or several rows, for the run.
delssome_group_seed_one() {
    local file="$1" condition="$2" description="$3"
    local matches count
    [ -f "${DELSSOME_GROUP_SEED_DIR}/${file}" ] || return 0
    matches="$(delssome_group_seed "${file}" "${condition}")" || exit 1
    # shellcheck disable=SC2086  # deliberate word splitting to count the matches
    count="$(set -- ${matches}; echo $#)"
    case "${count}" in
        1) [ ${matches} = "${DELSSOME_GROUP_SEED_MISSING}" ] || echo ${matches} ;;
        0) delssome_group_die "no seed row for ${description} in config/seeds/${file}" ;;
        *) delssome_group_die "expected one seed for ${description}, found ${count}:" \
               "${matches}-- each run takes exactly one seed; remove the duplicate rows" \
               "from config/seeds/${file}." ;;
    esac
}

# delssome_group_banner <phase> <detail...>
delssome_group_banner() {
    local phase="$1"
    shift
    echo "==================================================================="
    echo "DELSSOME group-level replication -- ${phase}"
    echo "  $*"
    echo "  data:    ${DELSSOME_GROUP_DATA_DIR}"
    echo "  outputs: ${DELSSOME_GROUP_OUT_DIR}"
    echo "==================================================================="
}
