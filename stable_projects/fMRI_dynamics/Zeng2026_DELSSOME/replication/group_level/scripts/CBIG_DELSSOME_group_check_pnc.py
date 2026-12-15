"""
Written by Tianchu Zeng and CBIG under MIT license:
https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
"""

# Phase 3 check: does the replicated PNC analysis support the paper's conclusions?
#
# Two claims to reproduce:
#   1. Cortical E/I ratio decreases with age across the PNC age groups, under both the
#      Euler and the DELSSOME arm.
#   2. The two arms agree -- the paper reports r = 0.96 across the age groups and
#      r = 0.98 between the regional maps. This is the cross-dataset generalization
#      result: the HCP-YA predictor is applied to PNC without any retraining.
#
# With no arguments, it reads this suite's outputs/ (and data/):
#
#     python scripts/CBIG_DELSSOME_group_check_pnc.py
#
# Exits non-zero if either claim fails.

import argparse
import sys

from CBIG_DELSSOME_group_analysis import (ARM_LABEL, ARMS, DEFAULT_DATA_DIR, DEFAULT_OUTPUT_DIR,
                                          PNC_N_GROUP, PUBLISHED_PNC, pnc_stats, print_locations)


def main():
    parser = argparse.ArgumentParser(description='Check the replicated PNC age-group analysis')
    parser.add_argument('--output_dir', default=DEFAULT_OUTPUT_DIR,
                        help='folder the phase scripts write to (default: %(default)s)')
    parser.add_argument('--data_dir', default=DEFAULT_DATA_DIR,
                        help='cohort data folder (default: %(default)s)')
    parser.add_argument('--alpha', type=float, default=0.05, help='significance level for the age association')
    parser.add_argument('--min_agreement', type=float, default=0.90,
                        help='minimum Euler-vs-DELSSOME correlation to accept')
    args = parser.parse_args()

    print_locations(args.output_dir, args.data_dir)

    result = pnc_stats(args.output_dir, args.data_dir, PNC_N_GROUP)
    failures = []

    for arm in ARMS:
        got = result['arms'][arm]
        published = PUBLISHED_PNC[arm]
        if got['n'] != got['n_expected']:
            print(f'[FAIL] {ARM_LABEL[arm]}: incomplete -- {got["n"]}/{got["n_expected"]} age groups')
            failures.append(f'{arm} incomplete')
            continue
        if not (got['r'] < 0 and got['p'] < args.alpha):
            print(f'[FAIL] {ARM_LABEL[arm]}: E/I does not decrease significantly with age '
                  f'(r={got["r"]:.4f}, p={got["p"]:.4g}); published r={published["r"]:.4f}, '
                  f'p={published["p"]:.4g}')
            failures.append(f'{arm} age association')
            continue
        print(f'[ OK ] {ARM_LABEL[arm]}: E/I decreases with age (r={got["r"]:.4f}, p={got["p"]:.4g}), '
              f'published r={published["r"]:.4f}, p={published["p"]:.4g}')

    for label, key in (('per-group', 'agreement_groups'), ('spatial ', 'agreement_spatial')):
        value = result[key]
        if not value >= args.min_agreement:
            print(f'[FAIL] Euler vs DELSSOME {label} agreement r={value:.4f} '
                  f'is below {args.min_agreement}; published r={PUBLISHED_PNC[key]:.4f}')
            failures.append(f'{key}')
        else:
            print(f'[ OK ] Euler vs DELSSOME {label} agreement r={value:.4f}, '
                  f'published r={PUBLISHED_PNC[key]:.4f}')

    if failures:
        print(f'\nFAILED: {", ".join(failures)}')
        return 1
    print('\nPNC age-group analysis reproduces the published conclusions.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
