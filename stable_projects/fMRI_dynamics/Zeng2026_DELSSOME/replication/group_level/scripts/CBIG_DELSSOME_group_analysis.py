"""
Written by Tianchu Zeng and CBIG under MIT license:
https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
"""

# Group-level replication analysis: re-derive the paper's group-level statistics from
# this replication's outputs and print them next to the published values.
#
# Invoked by CBIG_DELSSOME_group_04_analysis.sh. The loaders and statistics here are
# also imported by the CBIG_DELSSOME_group_check_*.py scripts, so all three phases
# agree on how a number is computed.
#
# With no arguments, it reads this suite's outputs/ (and data/):
#
#     python scripts/CBIG_DELSSOME_group_analysis.py

import argparse
import os
import warnings

import numpy as np
import pandas as pd
import torch
from scipy import stats

# --------------------------------------------------------------------------- #
# Default locations
# --------------------------------------------------------------------------- #
# Defaults: this suite's data/ and outputs/. An exported DELSSOME_GROUP_DATA_DIR /
# DELSSOME_GROUP_OUT_DIR overrides them; --data_dir / --output_dir override both.
SUITE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RELEASE_ROOT = os.path.dirname(os.path.dirname(SUITE_DIR))
DEFAULT_DATA_DIR = os.environ.get('DELSSOME_GROUP_DATA_DIR') or os.path.join(SUITE_DIR, 'data')
DEFAULT_OUTPUT_DIR = os.environ.get('DELSSOME_GROUP_OUT_DIR') or os.path.join(SUITE_DIR, 'outputs')

MODELS = ('pFIC', 'pMFM', 'Hopf')
ARMS = ('euler', 'delssome')
ARM_LABEL = {'euler': 'Euler', 'delssome': 'DELSSOME'}

N_SEED = 50
PNC_N_GROUP = 29
PNC_N_ROI = 68
PNC_EI_SEED = 'seed5'

# Published values, for reference in the report. Benchmark entries are the per-arm mean
# and standard deviation of the total FC+FCD cost over the 50 repetitions, plus the
# two-sided two-sample t-test between the arms.
PUBLISHED_BENCHMARK = {
    'pFIC': {'euler': (0.8003, 0.2582), 'delssome': (0.8433, 0.2306), 't': -0.8784, 'p': 0.382},
    'pMFM': {'euler': (0.9037, 0.4759), 'delssome': (0.7786, 0.3061), 't': 1.5630, 'p': 0.121},
    'Hopf': {'euler': (0.5041, 0.1249), 'delssome': (0.5266, 0.0763), 't': -1.0845, 'p': 0.281},
}
PUBLISHED_PNC = {
    'euler': {'r': -0.6424, 'p': 0.0002},
    'delssome': {'r': -0.6275, 'p': 0.0003},
    'agreement_groups': 0.9591,   # across the 29 per-group mean cortical E/I values
    'agreement_spatial': 0.9787,  # across the 68-region map
}

# Published cost-predictor performance on the held-out test groups, averaged over the 13
# groups, one entry per cost term (FC correlation, FC L1, FCD KS). These come from the runs
# that produced the released checkpoints in pretrained_models/group_level/.
#
# `lr` is the learning rate each model was trained with (also set in the predictor configs).
PUBLISHED_PREDICTOR = {
    'pFIC': {'lr': 1e-3,
             'mse': (0.016321, 0.006323, 0.021012),
             'corr': (0.887677, 0.749438, 0.893692)},
    'pMFM': {'lr': 1e-4,
             'mse': (0.036847, 0.006905, 0.047166),
             'corr': (0.743382, 0.692683, 0.650424)},
    'Hopf': {'lr': 1e-3,
             'mse': (0.001095, 0.002085, 0.004871),
             'corr': (0.983714, 0.947931, 0.977420)},
}

COST_TERMS = ('FC corr', 'FC L1', 'FCD KS')


# --------------------------------------------------------------------------- #
# Loaders
# --------------------------------------------------------------------------- #
def benchmark_total_losses(output_dir, model, arm, n_seed=N_SEED):
    """Total FC+FCD cost per repetition, as a length-n_seed array with NaN for gaps.

    Total cost is the sum of the three test-set terms, matching the published figures:
    FC correlation cost (1 - r), FC L1 cost, and FCD KS cost.
    """
    losses = np.full(n_seed, np.nan)
    for i, seed_nbr in enumerate(range(1, n_seed + 1)):
        path = os.path.join(output_dir, 'benchmark', model, arm, 'test', f'seed{seed_nbr}', 'test_results.pth')
        if not os.path.isfile(path):
            continue
        res = torch.load(path, map_location='cpu', weights_only=False)
        if len(res['corr_loss']) == 0:
            continue
        losses[i] = float(res['corr_loss'][0]) + float(res['l1_loss'][0]) + float(res['ks_loss'][0])
    return losses


def predictor_test_performance(output_dir, model):
    """Whole-test-set MSE and predicted-vs-ground correlation, one value per cost term.

    predictor_record.pth stores (n_test_group x 3) tables; both trainers report the
    "whole test set" figure as the mean over the groups, and this reproduces that exactly.
    Returns None when the record is absent.
    """
    path = os.path.join(output_dir, 'predictors', model, 'predictor_record', 'predictor_record.pth')
    if not os.path.isfile(path):
        return None
    record = torch.load(path, map_location='cpu', weights_only=False)
    return {'mse': record['mse_mean'].mean(dim=0).numpy(),
            'corr': record['corr_pred_ground'].mean(dim=0).numpy(),
            'n_group': int(record['mse_mean'].shape[0])}


def pnc_group_ages_years(data_dir, n_group=PNC_N_GROUP):
    """Per-group mean age in years, from each group's held-out validation participants."""
    ages = np.full(n_group, np.nan)
    for i, group in enumerate(range(1, n_group + 1)):
        path = os.path.join(data_dir, 'PNC', 'age_group', str(group), 'validation_subject_age.txt')
        if not os.path.isfile(path):
            continue
        months = pd.read_csv(path, header=None, index_col=False).to_numpy(dtype=float)
        ages[i] = float(np.mean(months)) / 12.0
    return ages


def pnc_regional_ei(output_dir, arm, n_group=PNC_N_GROUP, n_roi=PNC_N_ROI):
    """Regional E/I ratio, (n_group x n_roi), with NaN rows for groups that have no result."""
    ei = np.full((n_group, n_roi), np.nan)
    for i, group in enumerate(range(1, n_group + 1)):
        path = os.path.join(output_dir, 'pnc_age', arm, f'group{group}', 'EI_ratio', f'{PNC_EI_SEED}.pth')
        if not os.path.isfile(path):
            continue
        ei[i] = torch.load(path, map_location='cpu', weights_only=True)['ei_ratio'].squeeze().numpy()
    return ei


# --------------------------------------------------------------------------- #
# Statistics
# --------------------------------------------------------------------------- #
def benchmark_stats(output_dir, model, n_seed=N_SEED):
    """Per-arm mean/sd/n plus the two-sided two-sample t-test between the arms."""
    out = {'model': model}
    arrays = {}
    for arm in ARMS:
        values = benchmark_total_losses(output_dir, model, arm, n_seed)
        finite = values[np.isfinite(values)]
        arrays[arm] = finite
        out[arm] = {'mean': float(np.mean(finite)) if finite.size else float('nan'),
                    'sd': float(np.std(finite, ddof=1)) if finite.size > 1 else float('nan'),
                    'n': int(finite.size), 'n_expected': n_seed}
    if arrays['euler'].size > 1 and arrays['delssome'].size > 1:
        t_stat, p_value = stats.ttest_ind(arrays['euler'], arrays['delssome'])
        out['t'], out['p'] = float(t_stat), float(p_value)
    else:
        out['t'], out['p'] = float('nan'), float('nan')
    return out


def pnc_stats(output_dir, data_dir, n_group=PNC_N_GROUP):
    """Age-vs-E/I correlation per arm, plus the agreement between the two arms."""
    ages = pnc_group_ages_years(data_dir, n_group)
    out = {'ages': ages, 'arms': {}}
    mean_ei = {}
    for arm in ARMS:
        ei = pnc_regional_ei(output_dir, arm, n_group)
        mean_ei[arm] = ei.mean(axis=1)
        usable = np.isfinite(mean_ei[arm]) & np.isfinite(ages)
        if usable.sum() > 2:
            r_value, p_value = stats.pearsonr(ages[usable], mean_ei[arm][usable])
        else:
            r_value, p_value = float('nan'), float('nan')
        out['arms'][arm] = {'r': float(r_value), 'p': float(p_value),
                            'n': int(usable.sum()), 'n_expected': n_group,
                            'mean_ei': mean_ei[arm], 'regional_ei': ei}

    both = np.isfinite(mean_ei['euler']) & np.isfinite(mean_ei['delssome'])
    out['agreement_groups'] = (float(stats.pearsonr(mean_ei['euler'][both], mean_ei['delssome'][both])[0])
                               if both.sum() > 2 else float('nan'))
    # Spatial agreement: the two arms' 68-region maps, averaged over the age groups. An
    # all-NaN column means no group has produced that ROI yet, which nanmean warns about.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', RuntimeWarning)
        map_euler = np.nanmean(out['arms']['euler']['regional_ei'], axis=0)
        map_delssome = np.nanmean(out['arms']['delssome']['regional_ei'], axis=0)
    roi_ok = np.isfinite(map_euler) & np.isfinite(map_delssome)
    out['agreement_spatial'] = (float(stats.pearsonr(map_euler[roi_ok], map_delssome[roi_ok])[0])
                                if roi_ok.sum() > 2 else float('nan'))
    return out


# --------------------------------------------------------------------------- #
# Report
# --------------------------------------------------------------------------- #
def print_locations(output_dir, data_dir=None):
    """Echo the directories this run resolved to, so a no-argument invocation is unambiguous."""
    print(f'outputs: {output_dir}')
    if data_dir is not None:
        print(f'data:    {data_dir}')
    print()


def _coverage(done, expected):
    return f'{done}/{expected}' + ('' if done == expected else '  << incomplete')


def report_benchmark(output_dir, n_seed=N_SEED):
    print('Phase 2 -- Euler vs DELSSOME CMA-ES benchmark')
    print('  Total FC+FCD cost on the held-out test split, over the repetitions.')
    print()
    header = f'  {"model":6}  {"arm":9}  {"replication":>19}  {"published":>19}  {"runs":>12}'
    print(header)
    print('  ' + '-' * (len(header) - 2))
    rows = []
    for model in MODELS:
        result = benchmark_stats(output_dir, model, n_seed)
        rows.append(result)
        for arm in ARMS:
            got = result[arm]
            pub_mean, pub_sd = PUBLISHED_BENCHMARK[model][arm]
            print(f'  {model:6}  {ARM_LABEL[arm]:9}  {got["mean"]:9.4f} +/- {got["sd"]:6.4f}'
                  f'  {pub_mean:9.4f} +/- {pub_sd:6.4f}  {_coverage(got["n"], got["n_expected"]):>12}')
        pub = PUBLISHED_BENCHMARK[model]
        print(f'  {"":6}  {"t-test":9}  t={result["t"]:8.4f} p={result["p"]:6.4f}'
              f'  t={pub["t"]:8.4f} p={pub["p"]:6.4f}')
        print()
    return rows


def report_pnc(output_dir, data_dir, n_group=PNC_N_GROUP):
    print('Phase 3 -- PNC age groups (pFIC)')
    print('  Mean cortical E/I ratio against mean group age, across the age groups.')
    print()
    result = pnc_stats(output_dir, data_dir, n_group)
    for arm in ARMS:
        got = result['arms'][arm]
        pub = PUBLISHED_PNC[arm]
        print(f'  {ARM_LABEL[arm]:9}  replication r={got["r"]:7.4f} p={got["p"]:8.4g}'
              f'   published r={pub["r"]:7.4f} p={pub["p"]:8.4g}'
              f'   groups {_coverage(got["n"], got["n_expected"])}')
    print(f'  {"agreement":9}  per-group  r={result["agreement_groups"]:7.4f}'
          f'   published r={PUBLISHED_PNC["agreement_groups"]:7.4f}')
    print(f'  {"":9}  spatial    r={result["agreement_spatial"]:7.4f}'
          f'   published r={PUBLISHED_PNC["agreement_spatial"]:7.4f}')
    print()
    return result


def write_tables(report_dir, benchmark_rows, pnc_result):
    os.makedirs(report_dir, exist_ok=True)

    records = []
    for row in benchmark_rows:
        for arm in ARMS:
            pub_mean, pub_sd = PUBLISHED_BENCHMARK[row['model']][arm]
            records.append({'model': row['model'], 'arm': ARM_LABEL[arm],
                            'replication_mean': row[arm]['mean'], 'replication_sd': row[arm]['sd'],
                            'n_runs': row[arm]['n'], 'published_mean': pub_mean, 'published_sd': pub_sd,
                            'replication_t': row['t'], 'replication_p': row['p'],
                            'published_t': PUBLISHED_BENCHMARK[row['model']]['t'],
                            'published_p': PUBLISHED_BENCHMARK[row['model']]['p']})
    pd.DataFrame(records).to_csv(os.path.join(report_dir, 'benchmark.csv'), index=False)

    pd.DataFrame({'group': np.arange(1, len(pnc_result['ages']) + 1),
                  'mean_age_years': pnc_result['ages'],
                  'Euler_mean_cortical_EI': pnc_result['arms']['euler']['mean_ei'],
                  'DELSSOME_mean_cortical_EI': pnc_result['arms']['delssome']['mean_ei']}).to_csv(
        os.path.join(report_dir, 'pnc_age.csv'), index=False)


def main():
    parser = argparse.ArgumentParser(description='Group-level replication: published vs replication')
    parser.add_argument('--output_dir', default=DEFAULT_OUTPUT_DIR,
                        help='folder the phase scripts write to (default: %(default)s)')
    parser.add_argument('--data_dir', default=DEFAULT_DATA_DIR,
                        help='cohort data folder (default: %(default)s)')
    parser.add_argument('--report_dir', default=None,
                        help='where to write the CSV tables (default: print only, write nothing)')
    args = parser.parse_args()

    print()
    print_locations(args.output_dir, args.data_dir)
    benchmark_rows = report_benchmark(args.output_dir)
    pnc_result = report_pnc(args.output_dir, args.data_dir)

    if args.report_dir:
        write_tables(args.report_dir, benchmark_rows, pnc_result)

    print('Each run draws its own random seed and floating-point results vary across')
    print('machines, so individual runs differ. Read the aggregate statistics, not the')
    print('per-run values: the conclusions to reproduce are that neither benchmark arm')
    print('differs significantly from the other, and that E/I ratio falls with age in')
    print('PNC under both arms.')


if __name__ == '__main__':
    main()
