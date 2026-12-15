"""
Written by Tianchu Zeng and CBIG under MIT license:
https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
"""

# Phase 1 check: compare the newly trained cost predictors with the released ones.
#
# Compared on held-out test performance: mean squared error and predicted-vs-actual
# correlation, averaged over the 13 test groups. Weights and best validation loss are not
# compared. Both vary a lot between runs of the same configuration (each released predictor
# is the best of several such runs), while test performance does not.
#
# A lower MSE than the released predictor always passes; correlation must be within
# --corr_tol in either direction.
#
# With no arguments, it reads this suite's outputs/ (and data/):
#
#     python scripts/CBIG_DELSSOME_group_check_predictors.py
#
# Exits non-zero if any model fails.

import argparse
import os
import sys

import numpy as np
import torch

from CBIG_DELSSOME_group_analysis import (COST_TERMS, DEFAULT_OUTPUT_DIR, MODELS, PUBLISHED_PREDICTOR,
                                          RELEASE_ROOT, predictor_test_performance, print_locations)

RELEASED = {model: f'{model}_DK68_predictor.pth' for model in MODELS}


def released_dir():
    return os.path.join(RELEASE_ROOT, 'pretrained_models', 'group_level')


def load_checkpoint(path):
    if not os.path.isfile(path):
        return None
    return torch.load(path, map_location='cpu', weights_only=False)


def main():
    parser = argparse.ArgumentParser(description='Check the retrained DELSSOME cost predictors')
    parser.add_argument('--output_dir', default=DEFAULT_OUTPUT_DIR,
                        help='folder the phase scripts write to (default: %(default)s)')
    parser.add_argument('--models', nargs='+', default=list(MODELS), choices=list(MODELS))
    parser.add_argument('--corr_tol', type=float, default=0.05,
                        help='max absolute difference in predicted-vs-ground correlation, per cost term')
    parser.add_argument('--mse_tol', type=float, default=0.5,
                        help='max relative amount by which your test MSE may EXCEED the published one')
    args = parser.parse_args()

    print_locations(args.output_dir)

    failed = []
    for model in args.models:
        model_dir = os.path.join(args.output_dir, 'predictors', model)
        ours = predictor_test_performance(args.output_dir, model)
        if ours is None:
            print(f'[FAIL] {model}: no predictor_record.pth under {model_dir}')
            failed.append(model)
            continue
        published = PUBLISHED_PREDICTOR[model]

        # For information only: seed and best validation loss, from this run and from the
        # released file.
        checkpoint = load_checkpoint(os.path.join(model_dir, 'predictor_model.pth'))
        released = load_checkpoint(os.path.join(released_dir(), RELEASED[model]))
        seed = checkpoint.get('seed') if checkpoint else None
        best_val = min(checkpoint['val_loss']) if checkpoint and checkpoint.get('val_loss') else float('nan')
        best_epoch = len(checkpoint['val_loss']) if checkpoint and checkpoint.get('val_loss') else None
        released_val = (min(released['val_loss'])
                        if released and released.get('val_loss') else float('nan'))
        print(f'[info] {model}: seed {seed}, lr {published["lr"]:g}, best validation loss {best_val:.6f} '
              f'at epoch {best_epoch} (released {released_val:.6f}; for information only)')

        corr_delta = np.asarray(ours['corr']) - np.asarray(published['corr'])
        # Relative excess MSE; negative means this run is more accurate than published.
        mse_excess = (np.asarray(ours['mse']) - np.asarray(published['mse'])) / np.asarray(published['mse'])

        print(f'       {"cost term":10}  {"run corr":>9}  {"pub corr":>9}  {"d":>7}   '
              f'{"run mse":>9}  {"pub mse":>9}  {"excess":>8}')
        for i, term in enumerate(COST_TERMS):
            print(f'       {term:10}  {ours["corr"][i]:9.4f}  {published["corr"][i]:9.4f}  {corr_delta[i]:+7.4f}   '
                  f'{ours["mse"][i]:9.6f}  {published["mse"][i]:9.6f}  {mse_excess[i]:+7.1%}')

        problems = []
        if np.max(np.abs(corr_delta)) > args.corr_tol:
            worst = int(np.argmax(np.abs(corr_delta)))
            problems.append(f'correlation on {COST_TERMS[worst]} differs by {corr_delta[worst]:+.4f} '
                            f'(tol {args.corr_tol:.2f})')
        if np.max(mse_excess) > args.mse_tol:
            worst = int(np.argmax(mse_excess))
            problems.append(f'MSE on {COST_TERMS[worst]} exceeds published by {mse_excess[worst]:.1%} '
                            f'(tol {args.mse_tol:.0%})')

        if problems:
            print(f'[FAIL] {model}: {"; ".join(problems)}')
            failed.append(model)
        else:
            print(f'[ OK ] {model}: test performance matches the published predictor over '
                  f'{ours["n_group"]} test groups')

        if released is None:
            print(f'       [warn] released predictor not found at '
                  f'{os.path.join(released_dir(), RELEASED[model])}; no released validation loss to show')

    if failed:
        print(f'\nFAILED: {", ".join(failed)}')
        return 1
    print('\nAll checked predictors match the published test performance.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
