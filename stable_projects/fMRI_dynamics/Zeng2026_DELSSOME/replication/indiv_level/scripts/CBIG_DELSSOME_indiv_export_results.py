# Written by Tianchu Zeng, Fang Tian and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Distil a run's outputs into six small CSV tables.

A full run writes hundreds of gigabytes; these six tables, about half a megabyte in all,
hold the numbers the paper reports. README.md section 3.5 describes them.

Every table that can be built is built; the rest are reported as missing rather than
treated as an error, so this is worth running before phases 2 and 3 have finished.

Example::

    python scripts/CBIG_DELSSOME_indiv_export_results.py \\
        --cmaes-dir cmaes --out-dir outputs \\
        --datasets ABCD PNC ... LIFE TCP --train-datasets ABCD PNC ...

Exits non-zero only if nothing at all could be exported.
"""

import argparse
import glob
import os
import sys

from CBIG_DELSSOME_indiv_tables import (
    predictor_table,
    collect_costs,
    benchmark_tables,
    ei_summary_table,
    gamlss_dist_table,
    gamlss_centile_table,
)


def _write(table, out_dir, name, written, skipped, note=""):
    if table is None or (hasattr(table, "empty") and table.empty):
        skipped.append(f"{name}{note}")
        return
    path = os.path.join(out_dir, name)
    table.to_csv(path, index=False)
    written.append(f"{name} ({len(table)} rows)")


def export(args):
    export_dir = os.path.join(args.out_dir, "export")
    os.makedirs(export_dir, exist_ok=True)
    written, skipped = [], []

    # -- phase 1 ------------------------------------------------------------------
    # The seed folder is whatever phase 1 used, so glob for it rather than assuming 1.
    preds = sorted(glob.glob(os.path.join(
        args.cmaes_dir, "all", "train_indiv_DELSSOME-pfic", "test", "trial*", "seed*",
        "test_pred.csv")))
    if preds:
        if len(preds) > 1:
            print(f"[note] {len(preds)} test_pred.csv files; using the newest.")
            preds.sort(key=os.path.getmtime)
        _write(predictor_table(preds[-1]), export_dir, "predictor.csv", written, skipped)
    else:
        skipped.append("predictor.csv (no test_pred.csv; phase 1 not run)")

    # -- phase 2 ------------------------------------------------------------------
    costs = collect_costs(args.cmaes_dir, args.datasets, n_seed=args.n_seed)
    summary, stats_table = benchmark_tables(costs, train_datasets=args.train_datasets)
    _write(summary, export_dir, "benchmark.csv", written, skipped,
           " (no best_from_test.pth; phase 2 not run)")
    _write(stats_table, export_dir, "benchmark_stats.csv", written, skipped,
           " (nothing could be paired)")

    # -- phase 3 ------------------------------------------------------------------
    gamlss_input = os.path.join(args.out_dir, "apply", "gamlss_input.csv")
    if os.path.isfile(gamlss_input):
        _write(ei_summary_table(gamlss_input), export_dir, "ei_summary.csv",
               written, skipped)
    else:
        skipped.append("ei_summary.csv (no apply/gamlss_input.csv; phase 3 not run)")

    # -- phase 4 ------------------------------------------------------------------
    gamlss_dir = os.path.join(args.out_dir, "gamlss")
    _write(gamlss_dist_table(gamlss_dir), export_dir, "gamlss_dist_comparison.csv",
           written, skipped, " (phase 4 `search` not run)")
    _write(gamlss_centile_table(gamlss_dir, args.config_stem), export_dir,
           "gamlss_centiles.csv", written, skipped, " (phase 4 `fit` not run)")

    print(f"\nExported to {export_dir}")
    for line in written:
        print(f"  [ok]   {line}")
    for line in skipped:
        print(f"  [miss] {line}")
    if not written:
        raise SystemExit(
            f"[error] nothing could be exported from {args.out_dir}. Run at least one "
            f"phase first.")
    print(f"\n{len(written)} of {len(written) + len(skipped)} tables written.")
    return 0


def build_parser():
    p = argparse.ArgumentParser(
        description="Export a run's results as six CSV tables.")
    p.add_argument("--cmaes-dir", required=True, help="$DELSSOME_INDIV_CMAES_DIR.")
    p.add_argument("--out-dir", required=True, help="$DELSSOME_INDIV_OUT_DIR.")
    p.add_argument("--datasets", nargs="+", required=True, help="All 14.")
    p.add_argument("--train-datasets", nargs="+", default=None,
                   help="The 12 datasets pooled for the across-dataset test (Fig. 4a).")
    p.add_argument("--n-seed", type=int, default=1)
    p.add_argument("--config-stem", default="SHASHo2_bs_df4")
    return p


def main():
    sys.exit(export(build_parser().parse_args()))


if __name__ == "__main__":
    main()
