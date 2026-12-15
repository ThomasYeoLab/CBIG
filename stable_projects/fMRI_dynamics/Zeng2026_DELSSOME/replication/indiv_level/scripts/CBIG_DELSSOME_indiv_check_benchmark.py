# Written by Tianchu Zeng, Fang Tian and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Phase 2 verdict: does DELSSOME CMA-ES reach the same cost as Euler CMA-ES? (Fig. 4)

Fails if DELSSOME reaches a significantly higher cost than Euler (p < 0.05) in any scope;
warns if it reaches a significantly lower one.

Writes ``export/benchmark.csv`` (per dataset and arm) and ``export/benchmark_stats.csv``
(the paired tests). Neither carries a participant identifier.

Example::

    python scripts/CBIG_DELSSOME_indiv_check_benchmark.py \\
        --cmaes-dir cmaes --datasets ABCD PNC LIFE TCP --out-dir outputs/export

Exits non-zero if the comparison contradicts the paper.
"""

import argparse
import os
import sys

from CBIG_DELSSOME_indiv_tables import collect_costs, benchmark_tables

#: Two-sided paired t-test p-values the paper reports for this comparison, printed beside
#: the replication's own purely so a reader can see both.
PUBLISHED_P = {
    "across 12 datasets": 0.892,   # df = 11, one pair per dataset
    "LIFE": 0.196,                 # df = 19, out of distribution
    "TCP": 0.567,                  # df = 19, out of distribution
}
ALPHA = 0.05


def check(args):
    costs = collect_costs(args.cmaes_dir, args.datasets, n_seed=args.n_seed)
    if costs.empty:
        raise SystemExit(
            f"[error] no best_from_test.pth found under {args.cmaes_dir} for "
            f"{', '.join(args.datasets)}. Run phase 2 first, and check that the Euler arm "
            f"is in place (README.md section 2).")

    summary, stats_table = benchmark_tables(costs, train_datasets=args.train_datasets)
    os.makedirs(args.out_dir, exist_ok=True)
    summary.to_csv(os.path.join(args.out_dir, "benchmark.csv"), index=False)
    stats_table.to_csv(os.path.join(args.out_dir, "benchmark_stats.csv"), index=False)
    print(f"Wrote benchmark.csv ({len(summary)} rows) and "
          f"benchmark_stats.csv ({len(stats_table)} rows) to {args.out_dir}\n")

    if stats_table.empty:
        raise SystemExit(
            "[error] nothing could be paired: every dataset is missing one of the two "
            "arms. Run phase 2, and generate (README.md section 2.2) or copy in the Euler arm.")

    print(f"{'scope':<22}{'n':>4}{'df':>4}{'Euler':>10}{'DELSSOME':>10}"
          f"{'diff':>10}{'t':>9}{'p':>9}   published p")
    for _, r in stats_table.iterrows():
        pub = PUBLISHED_P.get(r.scope)
        pub_s = f"{pub:.3f}" if pub is not None else "-"
        print(f"{r.scope:<22}{r.n_pair:>4}{r['df']:>4}{r.mean_euler:>10.4f}"
              f"{r.mean_delssome:>10.4f}{r.mean_difference:>+10.4f}{r.t:>9.3f}"
              f"{r.p_value:>9.4f}   {pub_s}")
    print()

    worse = stats_table[(stats_table.p_value < ALPHA) & (stats_table.mean_difference > 0)]
    better = stats_table[(stats_table.p_value < ALPHA) & (stats_table.mean_difference <= 0)]
    if not better.empty:
        print(f"[warn] DELSSOME reached a significantly LOWER cost than Euler in "
              f"{len(better)} scope(s): {', '.join(better.scope)}. That does not "
              f"contradict the paper, but it is not what the paper found either.")
    if not worse.empty:
        for _, r in worse.iterrows():
            print(f"  {r.scope}: DELSSOME cost is {r.mean_difference:+.4f} higher, "
                  f"t = {r.t:.3f}, p = {r.p_value:.4g}")
        raise Exception(
            f"Failed. DELSSOME CMA-ES reached a significantly HIGHER cost than Euler "
            f"CMA-ES in {len(worse)}/{len(stats_table)} scope(s). The paper reports no "
            f"such difference (Fig. 4).")
    print(f"Passed! No scope shows DELSSOME performing significantly worse than Euler, "
          f"across {len(stats_table)} paired comparison(s).")
    return 0


def build_parser():
    p = argparse.ArgumentParser(
        description="Test the paper's Euler-vs-DELSSOME claim on the test participants.")
    p.add_argument("--cmaes-dir", required=True, help="$DELSSOME_INDIV_CMAES_DIR.")
    p.add_argument("--datasets", nargs="+", required=True)
    p.add_argument("--train-datasets", nargs="+", default=None,
                   help="The 12 datasets pooled for the across-dataset test (Fig. 4a). "
                   "Any other dataset is reported on its own row only.")
    p.add_argument("--n-seed", type=int, default=1,
                   help="Searches merged per participant; sets the aggregation folder "
                   "name. The published runs used 1.")
    p.add_argument("--out-dir", required=True)
    return p


def main():
    sys.exit(check(build_parser().parse_args()))


if __name__ == "__main__":
    main()
