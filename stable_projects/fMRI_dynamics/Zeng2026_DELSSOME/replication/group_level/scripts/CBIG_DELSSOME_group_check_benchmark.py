"""
Written by Tianchu Zeng and CBIG under MIT license:
https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
"""

# Phase 2 check: does the replicated benchmark support the paper's conclusion?
#
# The paper reports no significant difference in test cost between the DELSSOME and Euler
# arms. The check is a two-sample t-test between the arms. Mean costs are compared with
# the published ones only as a warning, since the hardware differs.
#
# With no arguments, it reads this suite's outputs/ (and data/):
#
#     python scripts/CBIG_DELSSOME_group_check_benchmark.py
#
# Exits non-zero if any model fails.

import argparse
import sys

from CBIG_DELSSOME_group_analysis import (ARM_LABEL, ARMS, DEFAULT_OUTPUT_DIR, MODELS, N_SEED,
                                          PUBLISHED_BENCHMARK, benchmark_stats, print_locations)


def main():
    parser = argparse.ArgumentParser(description='Check the replicated Euler vs DELSSOME benchmark')
    parser.add_argument('--output_dir', default=DEFAULT_OUTPUT_DIR,
                        help='folder the phase scripts write to (default: %(default)s)')
    parser.add_argument('--models', nargs='+', default=list(MODELS), choices=list(MODELS))
    parser.add_argument('--alpha', type=float, default=0.05, help='significance level for the arm comparison')
    parser.add_argument('--mean_tol', type=float, default=0.20,
                        help='relative drift in mean cost that triggers a warning (not a failure)')
    args = parser.parse_args()

    print_locations(args.output_dir)

    failed = []
    for model in args.models:
        result = benchmark_stats(args.output_dir, model, N_SEED)

        missing = [f'{ARM_LABEL[arm]} {result[arm]["n"]}/{result[arm]["n_expected"]}'
                   for arm in ARMS if result[arm]['n'] != result[arm]['n_expected']]
        if missing:
            print(f'[FAIL] {model}: incomplete -- {", ".join(missing)}')
            failed.append(model)
            continue

        if result['p'] <= args.alpha:
            print(f'[FAIL] {model}: arms differ significantly (t={result["t"]:.4f}, p={result["p"]:.4g} '
                  f'<= {args.alpha}); the published comparison is non-significant '
                  f'(t={PUBLISHED_BENCHMARK[model]["t"]:.4f}, p={PUBLISHED_BENCHMARK[model]["p"]:.4g})')
            failed.append(model)
            continue

        print(f'[ OK ] {model}: no significant difference between arms (t={result["t"]:.4f}, p={result["p"]:.4g}), '
              f'published (t={PUBLISHED_BENCHMARK[model]["t"]:.4f}, p={PUBLISHED_BENCHMARK[model]["p"]:.4g})')

        for arm in ARMS:
            published_mean = PUBLISHED_BENCHMARK[model][arm][0]
            drift = abs(result[arm]['mean'] - published_mean) / published_mean
            if drift > args.mean_tol:
                print(f'       [warn] {ARM_LABEL[arm]} mean cost {result[arm]["mean"]:.4f} is '
                      f'{drift:.1%} from the published {published_mean:.4f}')

    if failed:
        print(f'\nFAILED: {", ".join(failed)}')
        return 1
    print('\nAll checked models reproduce the published conclusion.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
