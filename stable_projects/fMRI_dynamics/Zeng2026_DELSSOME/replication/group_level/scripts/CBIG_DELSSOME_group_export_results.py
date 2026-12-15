"""
Written by Tianchu Zeng and CBIG under MIT license:
https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
"""

# Group-level replication export: write the key results in outputs/ as five small CSV
# tables, so a run can be inspected and compared without the 8.6 GB of raw outputs.
#
#     python scripts/CBIG_DELSSOME_group_export_results.py
#
# Only derived values are exported (cost terms, fitted parameters, E/I maps); nothing
# participant-level. With no arguments, it reads this suite's outputs/ and data/. Missing
# runs are skipped and counted, so a partial replication gives a shorter table.
# README.md section 3.6 describes the tables.

import argparse
import os

import numpy as np
import pandas as pd
import torch

from CBIG_DELSSOME_group_analysis import (ARM_LABEL, ARMS, COST_TERMS, DEFAULT_DATA_DIR, DEFAULT_OUTPUT_DIR,
                                          MODELS, N_SEED, PNC_EI_SEED, PNC_N_GROUP, PNC_N_ROI,
                                          pnc_group_ages_years, print_locations)

DEFAULT_EXPORT_DIR = os.path.join(DEFAULT_OUTPUT_DIR, 'export')

# The optimizers all carry a 3N+1 parameter vector in the same order -- N regional
# parameters, N more, the global coupling G, then N noise amplitudes. Only the meaning of
# the first two blocks differs by model; README.md section 3.6 tabulates it.
N_PARAM = 3 * PNC_N_ROI + 1

# 10 significant digits: enough for any comparison here, and keeps the files small.
FLOAT_FORMAT = '%.10g'


def param_columns():
    return [f'param{i:03d}' for i in range(1, N_PARAM + 1)]


def roi_columns():
    return [f'roi{i:03d}' for i in range(1, PNC_N_ROI + 1)]


def write_csv(frame, export_dir, name):
    path = os.path.join(export_dir, name)
    frame.to_csv(path, index=False, float_format=FLOAT_FORMAT)
    print(f'  {name:22} {len(frame):5d} rows  ->  {path}')
    return path


# --------------------------------------------------------------------------- #
# Phase 1 -- cost predictors
# --------------------------------------------------------------------------- #
def export_predictors(output_dir, export_dir):
    """One row per (model, test group, cost term) of predictor_record.pth."""
    records = []
    for model in MODELS:
        path = os.path.join(output_dir, 'predictors', model, 'predictor_record', 'predictor_record.pth')
        if not os.path.isfile(path):
            print(f'  [skip] {model}: no predictor_record.pth')
            continue
        record = torch.load(path, map_location='cpu', weights_only=False)
        for group in range(record['mse_mean'].shape[0]):
            for term, name in enumerate(COST_TERMS):
                records.append({'model': model, 'test_group': group + 1, 'cost_term': name,
                                'mse_mean': float(record['mse_mean'][group, term]),
                                'mse_std': float(record['mse_std'][group, term]),
                                'corr_pred_ground': float(record['corr_pred_ground'][group, term])})
    return write_csv(pd.DataFrame(records), export_dir, 'predictors.csv')


# --------------------------------------------------------------------------- #
# Phase 2 -- Euler vs DELSSOME benchmark
# --------------------------------------------------------------------------- #
def export_benchmark(output_dir, export_dir, n_seed=N_SEED):
    """One row per benchmark run: costs go to benchmark.csv, fitted parameters to
    benchmark_params.csv.
    """
    costs, params = [], []
    missing = 0
    for model in MODELS:
        for arm in ARMS:
            for seed_nbr in range(1, n_seed + 1):
                path = os.path.join(output_dir, 'benchmark', model, arm, 'test', f'seed{seed_nbr}',
                                    'test_results.pth')
                if not os.path.isfile(path):
                    missing += 1
                    continue
                res = torch.load(path, map_location='cpu', weights_only=False)
                if len(res['corr_loss']) == 0:
                    missing += 1
                    continue
                corr, l1, ks = float(res['corr_loss'][0]), float(res['l1_loss'][0]), float(res['ks_loss'][0])
                key = {'model': model, 'arm': ARM_LABEL[arm], 'seed_nbr': seed_nbr,
                       'seed': int(res['seed']) if 'seed' in res else -1}
                costs.append({**key, 'corr_loss': corr, 'l1_loss': l1, 'ks_loss': ks,
                              'total_cost': corr + l1 + ks})
                params.append({**key,
                               **dict(zip(param_columns(), res['parameter'][:, 0].numpy().astype(float)))})
    if missing:
        print(f'  [note] {missing} benchmark run(s) had no usable test_results.pth and were skipped')
    write_csv(pd.DataFrame(costs), export_dir, 'benchmark.csv')
    return write_csv(pd.DataFrame(params, columns=['model', 'arm', 'seed_nbr', 'seed'] + param_columns()),
                     export_dir, 'benchmark_params.csv')


# --------------------------------------------------------------------------- #
# Phase 3 -- PNC age groups
# --------------------------------------------------------------------------- #
def export_pnc(output_dir, data_dir, export_dir, n_group=PNC_N_GROUP):
    """One row per (arm, age group): the 68-region E/I map, and the fitted parameters."""
    ages = pnc_group_ages_years(data_dir, n_group)
    ei_rows, param_rows = [], []
    missing = 0
    for arm in ARMS:
        for group in range(1, n_group + 1):
            path = os.path.join(output_dir, 'pnc_age', arm, f'group{group}', 'EI_ratio', f'{PNC_EI_SEED}.pth')
            if not os.path.isfile(path):
                missing += 1
                continue
            res = torch.load(path, map_location='cpu', weights_only=False)
            ei = res['ei_ratio'].squeeze().numpy().astype(float)
            key = {'arm': ARM_LABEL[arm], 'group': group}
            ei_rows.append({**key, 'mean_age_years': float(ages[group - 1]),
                            'mean_cortical_ei': float(np.mean(ei)),
                            **dict(zip(roi_columns(), ei))})
            param_rows.append({**key,
                               **dict(zip(param_columns(), res['parameter'][:, 0].numpy().astype(float)))})
    if missing:
        print(f'  [note] {missing} PNC group(s) had no EI_ratio/{PNC_EI_SEED}.pth and were skipped')
    write_csv(pd.DataFrame(ei_rows, columns=['arm', 'group', 'mean_age_years', 'mean_cortical_ei'] + roi_columns()),
              export_dir, 'pnc_ei_ratio.csv')
    return write_csv(pd.DataFrame(param_rows, columns=['arm', 'group'] + param_columns()),
                     export_dir, 'pnc_params.csv')


def main():
    parser = argparse.ArgumentParser(
        description='Export the group-level replication results as five CSV tables')
    parser.add_argument('--output_dir', default=DEFAULT_OUTPUT_DIR,
                        help='folder the phase scripts write to (default: %(default)s)')
    parser.add_argument('--data_dir', default=DEFAULT_DATA_DIR,
                        help='cohort data folder (default: %(default)s)')
    parser.add_argument('--export_dir', default=DEFAULT_EXPORT_DIR,
                        help='where to write the CSV tables (default: %(default)s)')
    args = parser.parse_args()

    print()
    print_locations(args.output_dir, args.data_dir)
    os.makedirs(args.export_dir, exist_ok=True)

    print('Exporting:')
    export_predictors(args.output_dir, args.export_dir)
    export_benchmark(args.output_dir, args.export_dir)
    export_pnc(args.output_dir, args.data_dir, args.export_dir)

    print()
    print(f'Written to {args.export_dir}/')


if __name__ == '__main__':
    main()
