# Written by Tianchu Zeng, Fang Tian and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Phase 1 verdict: did the cost predictor learn the FC+FCD cost function?

Summarises the tester's per-prediction dump into ``export/predictor.csv`` and judges it.

Fails if any (dataset, cost term) has a predicted-vs-Euler cost correlation below
``MIN_CORR`` on the held-out test participants.
Optionally compares with the ``predictor.csv`` of an earlier run (``--reference``); a
difference there is only a warning.

Example::

    python scripts/CBIG_DELSSOME_indiv_check_predictor.py \\
        --test-pred cmaes/all/train_indiv_DELSSOME-pfic/test/trial1/seed1/test_pred.csv \\
        --out outputs/export/predictor.csv

Exits non-zero if the predictor is not predicting.
"""

import argparse
import os
import sys

import pandas as pd

from CBIG_DELSSOME_indiv_tables import predictor_table

#: Correlation below which the predictor is not tracking the cost at all. This is a
#: sanity floor of our choosing, NOT a figure from the paper -- a predictor at 0.5 is
#: already far too weak to drive CMA-ES, so anything under it is a broken run.
MIN_CORR = 0.5
#: Relative drift in MSE against the earlier run that is worth mentioning but not failing on.
DRIFT_TOL = 0.5


def compare_with_reference(table, reference_path):
    """Print how this run's predictor compares with an earlier one. Never fails."""
    if not reference_path:
        return
    if not os.path.isfile(reference_path):
        print(f"[note] no reference at {reference_path}; skipping the comparison.")
        return
    ref = pd.read_csv(reference_path)
    merged = table.merge(ref, on=["dataset", "cost_term"], suffixes=("", "_ref"))
    if merged.empty:
        print("[note] no overlapping (dataset, cost term) rows with the reference.")
        return
    drifted = merged[
        (merged.mse_mean > merged.mse_mean_ref * (1 + DRIFT_TOL))
        | (merged.corr_pred_ground < merged.corr_pred_ground_ref - 0.1)
    ]
    if drifted.empty:
        print(f"[ok]   all {len(merged)} (dataset, cost term) rows are in line with the reference.")
        return
    print(f"[warn] {len(drifted)}/{len(merged)} row(s) drifted from the reference:")
    for _, r in drifted.iterrows():
        print(f"       {r.dataset:<9} {r.cost_term:<10} "
              f"mse {r.mse_mean:.5g} (reference {r.mse_mean_ref:.5g}), "
              f"corr {r.corr_pred_ground:.3f} (reference {r.corr_pred_ground_ref:.3f})")


def check(args):
    if not os.path.isfile(args.test_pred):
        raise SystemExit(
            f"[error] no predictions at {args.test_pred}. Run phase 1 first -- the tester "
            f"writes this file into its test-phase run directory.")
    table = predictor_table(args.test_pred)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    table.to_csv(args.out, index=False)
    print(f"Wrote {args.out} ({len(table)} rows, "
          f"{table.dataset.nunique()} datasets)\n")

    print(table.to_string(index=False, float_format=lambda v: f"{v:.5g}"))
    print()

    compare_with_reference(table, args.reference)

    bad = table[table.corr_pred_ground.isna() | (table.corr_pred_ground < MIN_CORR)]
    if not bad.empty:
        for _, r in bad.iterrows():
            print(f"  {r.dataset} / {r.cost_term}: "
                  f"predicted-vs-ground correlation {r.corr_pred_ground:.3f}")
        raise Exception(
            f"Failed. {len(bad)}/{len(table)} (dataset, cost term) pair(s) fall below a "
            f"predicted-vs-ground correlation of {MIN_CORR}; the predictor is not "
            f"tracking the cost, so phases 2 and 3 would not be meaningful.")
    print(f"Passed! The predictor tracks Euler-integrated cost on all "
          f"{len(table)} (dataset, cost term) pairs.")
    return 0


def build_parser():
    p = argparse.ArgumentParser(
        description="Summarise and judge the individual-level cost predictor.")
    p.add_argument("--test-pred", required=True,
                   help="test_pred.csv written by CBIG_DELSSOME_indiv_predictor_tester.py.")
    p.add_argument("--reference", default="",
                   help="Optional: predictor.csv exported from an earlier run, to compare with.")
    p.add_argument("--out", required=True, help="Where to write the exported table.")
    return p


def main():
    sys.exit(check(build_parser().parse_args()))


if __name__ == "__main__":
    main()
