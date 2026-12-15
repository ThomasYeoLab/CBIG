#!/usr/bin/env bash
# Written by Tianchu Zeng and CBIG under MIT license: https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
#
# Phase 4 -- re-derive the published group-level statistics from this replication's
# outputs and print them side by side with the paper's values.
#
#     bash CBIG_DELSSOME_group_04_analysis.sh
#
# Reports whatever Phases 1-3 have produced and says so when a section is incomplete,
# so it is useful before the full 300-run benchmark has finished.

set -euo pipefail
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/CBIG_DELSSOME_group_00_setup_env.sh"

delssome_group_banner "Phase 4: analysis" "published vs replication"
delssome_group_activate_env

report_dir="${DELSSOME_GROUP_OUT_DIR}/report"
mkdir -p "${report_dir}"

python -u "${DELSSOME_GROUP_SCRIPT_DIR}/CBIG_DELSSOME_group_analysis.py" \
    --output_dir "${DELSSOME_GROUP_OUT_DIR}" \
    --data_dir "${DELSSOME_GROUP_DATA_DIR}" \
    --report_dir "${report_dir}" | tee "${report_dir}/summary.txt"

echo
echo "Report written to ${report_dir}/"
