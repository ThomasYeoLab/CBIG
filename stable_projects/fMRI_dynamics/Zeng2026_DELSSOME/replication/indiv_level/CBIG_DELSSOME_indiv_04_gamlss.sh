#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
# Co-authored by Fang Tian
#
# Phase 4 -- the normative lifespan trajectory of cortical E/I ratio (paper Figs. 5-6).
#
#     bash CBIG_DELSSOME_indiv_04_gamlss.sh [fit|rois|search|all]     (default: fit)
#
#   fit     the published model: SHASHo2, cubic B-spline age with df 4 on mu and 3 on
#           sigma, sex a fixed effect, scanner site a random effect, nu and tau constant
#   rois    the same model for each of the 68 regional E/I ratios (Fig. 6)
#   search  the distribution comparison behind that choice -- refits over every family in
#           config/gamlss/dist_search.txt and ranks by BIC. Expensive.
#   all     search -> fit -> rois
#
# Everything here calls indiv_level/GAMLSS/ unchanged -- this phase only supplies the
# cohort table phase 3 built, and the configs the paper used.
#
# Overridable: DELSSOME_INDIV_GAMLSS_INPUT, DELSSOME_INDIV_GAMLSS_CONFIG,
# DELSSOME_INDIV_DIST_LIST (a shorter distribution list for the search step).

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_indiv_00_setup_env.sh"

selection="${1:-fit}"
case "${selection}" in
    fit | rois | search | all) ;;
    *) delssome_indiv_die "usage: $(basename "$0") [fit|rois|search|all]" ;;
esac

GAMLSS_DIR="${DELSSOME_ROOT}/indiv_level/GAMLSS"
CONFIG_NAME="${DELSSOME_INDIV_GAMLSS_CONFIG:-SHASHo2_bs_df4.json}"
CONFIG_STEM="${CONFIG_NAME%.json}"
INPUT="${DELSSOME_INDIV_GAMLSS_INPUT:-${DELSSOME_INDIV_OUT_DIR}/apply/gamlss_input.csv}"
# The response variable. CBIG_compare_gamlss_dists.R hard-codes this name too, so the
# search step's directory layout has to agree with it.
TARGET="ei_ratio_mean"
OUT="${DELSSOME_INDIV_OUT_DIR}/gamlss"

delssome_indiv_banner "Phase 4: GAMLSS normative trajectory" \
    "${selection}; model: ${CONFIG_STEM}"
# Activate first: this environment provides Rscript and the gamlss packages.
delssome_indiv_activate_env

if ! command -v Rscript >/dev/null 2>&1; then
    echo "[skip] Rscript not available. The individual-level conda environment provides it"
    echo "       along with the gamlss packages:"
    echo "       conda env create -f ${DELSSOME_ROOT}/indiv_level/environment.yml"
    exit 0
fi

[ -f "${INPUT}" ] ||
    delssome_indiv_die "no cohort table at ${INPUT}. Run phase 3 first," \
        "or point DELSSOME_INDIV_GAMLSS_INPUT at your own."

n_row="$(($(wc -l < "${INPUT}") - 1))"
echo "Fitting over ${n_row} participants from ${INPUT}"
# A normative curve over a few hundred participants is not the paper's claim; say so rather
# than letting a thin run look like a replication.
if [ "${n_row}" -lt 1000 ]; then
    echo "[warn] the paper fitted 12,005 participants; a table this small will not"
    echo "       reproduce the published centiles."
fi
mkdir -p "${OUT}"

run_search() {
    # Overridable so a shorter sweep is possible: 47 families over 12,005 participants is
    # slow, and most of them are never in contention.
    local list="${DELSSOME_INDIV_DIST_LIST:-${DELSSOME_INDIV_CONFIG_DIR}/gamlss/dist_search.txt}"
    [ -f "${list}" ] || delssome_indiv_die "no distribution list at ${list}"
    local dist n=0
    while read -r dist; do
        case "${dist}" in ''|\#*) continue ;; esac
        n=$((n + 1))
        echo "--- distribution ${n}: ${dist} ---"
        # The <dist>/<target> nesting is required, not cosmetic: CBIG_compare_gamlss_dists.R
        # reads the family from the grandparent directory of each fitted_model.rds and
        # SKIPS any whose parent is not the target variable. Flatten this and the
        # comparison silently finds nothing to compare.
        Rscript "${GAMLSS_DIR}/CBIG_fit_gamlss_model.R" \
            "${GAMLSS_DIR}/configs/${CONFIG_NAME}" \
            --input_data "${INPUT}" \
            --distribution "${dist}" \
            --output_dir "${OUT}/dist_search/${dist}/${TARGET}" \
            || echo "[warn] ${dist} failed (did not converge or errored); skipping it"
    done < "${list}"
    echo "--- ranking ${n} distributions by BIC ---"
    Rscript "${GAMLSS_DIR}/CBIG_compare_gamlss_dists.R" "${OUT}/dist_search"
    # The comparison exits 0 whether or not it matched anything, so check the artefact.
    [ -f "${OUT}/dist_search/distribution_comparison.csv" ] ||
        delssome_indiv_die "the distribution comparison produced no ranking." \
            "Check that each fit landed at dist_search/<family>/${TARGET}/fitted_model.rds."
}

run_fit() {
    echo "--- fitting ${CONFIG_STEM} on ei_ratio_mean ---"
    Rscript "${GAMLSS_DIR}/CBIG_fit_gamlss_model.R" \
        "${GAMLSS_DIR}/configs/${CONFIG_NAME}" \
        --input_data "${INPUT}" \
        --output_dir "${OUT}/${CONFIG_STEM}"
}

run_rois() {
    # Fig. 6: the same model per region, 68 fits.
    local roi
    for roi in $(seq 0 67); do
        echo "--- ROI ${roi}/67 ---"
        Rscript "${GAMLSS_DIR}/CBIG_fit_gamlss_model.R" \
            "${GAMLSS_DIR}/configs/${CONFIG_NAME}" \
            --input_data "${INPUT}" \
            --target "ei_ratio_roi_${roi}" \
            --output_dir "${OUT}/${CONFIG_STEM}_rois/ei_ratio_roi_${roi}" \
            || echo "[warn] ROI ${roi} failed (did not converge or errored); skipping it"
    done
}

case "${selection}" in
    search) run_search ;;
    fit)    run_fit ;;
    rois)   run_rois ;;
    all)    run_search; run_fit; run_rois ;;
esac

echo
echo "Checking the model selection and centiles..."
python -u "${DELSSOME_INDIV_SCRIPT_DIR}/CBIG_DELSSOME_indiv_check_gamlss.py" \
    --gamlss-dir "${OUT}" \
    --config-stem "${CONFIG_STEM}" \
    --out-dir "${DELSSOME_INDIV_OUT_DIR}/export"
