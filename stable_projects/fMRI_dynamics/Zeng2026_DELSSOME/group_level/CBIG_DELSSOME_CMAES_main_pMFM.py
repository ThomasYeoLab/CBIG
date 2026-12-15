"""
Written by Tianchu Zeng and CBIG under MIT license:
https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md
"""

import argparse
import configparser
import torch
import numpy as np
import os
from CBIG_DELSSOME_pMFM_optimizer import pMFM_Validator, pMFM_Tester, train_help_function
from utils.CBIG_DELSSOME_pFIC_utils import convert_csv_to_tensor, convert_mat_to_tensor, set_torch_default


def optimize_body(mode,
                  config_path,
                  seed_nbr,
                  input_dir,
                  output_dir,
                  num_epochs,
                  trials,
                  train_mode,
                  next_epoch=0,
                  seed=None,
                  device='cpu'):
    """There are four modes in this function:
    1. train: train pFIC model
    2. validation: validate pFIC model
    3. test: test pFIC model

    Args:
        mode (str): choices from ['train', 'validation', 'test']
        config_path (str): config file path
        seed_nbr (int): for distinguish multiple seeds, normally integer from 1 to 5
        input_dir (str): the directory storing input files
        output_dir (str): the directory used to store output files
        num_epochs (int): number of CMA-ES training epochs
        trials (int): Max number of restarting allowed during CMA-ES training when failed
        train_mode (str): choices from ['DELSSOME', 'Euler']
        next_epoch (int, optional): for continual training. Default to 0.
        seed (int, optional): random seed for replication. Default to None and it will be saved out automatically
        device (str or torch.device, optional): the device to run on. Default to 'cpu'.
    """

    if not os.path.exists(config_path):
        raise Exception("The config file path does not exist.")

    seed_nbr = int(seed_nbr)
    num_epochs = int(num_epochs)
    trials = int(trials)
    if train_mode == 'DELSSOME':
        dl_epoch_range = np.arange(0, num_epochs)
        euler_epoch_range = []
    elif train_mode == 'Euler':
        dl_epoch_range = []
        euler_epoch_range = np.arange(0, num_epochs)
    else:
        raise Exception("train_mode not valid. Please choose from ['DELSSOME', 'Euler']")
    if seed is not None:
        seed = int(seed)

    config = configparser.ConfigParser()
    config.read(config_path)

    # Read inputs. They are moved onto the chosen device once, here; everything
    # downstream (the simulators, the cost predictor, CMA-ES) follows them.
    myelin = convert_csv_to_tensor(input_dir, 'myelin.csv').to(device)
    rsfc_gradient = convert_csv_to_tensor(input_dir, 'rsfc_gradient.csv').to(device)
    sc_mat = convert_csv_to_tensor(input_dir, f'SC_{mode}.csv').to(device)
    sc_euler = sc_mat / torch.max(sc_mat) * 0.02
    if mode in ['train', 'validation', 'test']:
        fc_emp = convert_csv_to_tensor(input_dir, f'FC_{mode}.csv').to(device)
        fcd_cdf_emp = convert_mat_to_tensor(input_dir, f'FCD_CDF_{mode}.mat', 'FCD_CDF').to(device)
        fcd_cdf_emp = fcd_cdf_emp / fcd_cdf_emp[-1, 0]

    if mode == 'train':
        save_param_dir = os.path.join(output_dir, f'train/seed{seed_nbr}')
        state = train_help_function(config=config,
                                    myelin=myelin,
                                    RSFC_gradient=rsfc_gradient,
                                    sc_mat=sc_mat,
                                    fc_emp=fc_emp,
                                    fcd_cdf_emp=fcd_cdf_emp,
                                    save_param_dir=save_param_dir,
                                    num_epochs=num_epochs,
                                    dl_epoch_range=dl_epoch_range,
                                    euler_epoch_range=euler_epoch_range,
                                    trials=trials,
                                    next_epoch=next_epoch,
                                    seed=seed,
                                    device=device)
        return state

    elif mode == 'validation':
        save_param_dir = os.path.join(output_dir, f'train/seed{seed_nbr}')
        val_dir = os.path.join(output_dir, f'validation/seed{seed_nbr}')
        mfm_validator = pMFM_Validator(config, save_param_dir, val_dir, device=device)
        mfm_validator.val_best_parameters_all_epochs(sc_euler, fc_emp, fcd_cdf_emp, num_epochs, seed=seed)

    elif mode == 'test':
        # Only this seed's validation results are pooled. To pick the best parameters
        # across all seeds instead, widen the range to range(1, seed_nbr + 1).
        val_dirs = [os.path.join(output_dir, f'validation/seed{i}') for i in range(seed_nbr, seed_nbr + 1)]
        test_dir = os.path.join(output_dir, f'test/seed{seed_nbr}')
        mfm_tester = pMFM_Tester(config, val_dirs, test_dir, trained_epochs=num_epochs, device=device)
        mfm_tester.test(sc_euler, fc_emp, fcd_cdf_emp, seed=seed)

    else:
        raise Exception("Mode not valid.")

    return 0


def optimize_with_args(args, seed_nbr, device, mode=None):
    if mode is None:
        mode = args.mode
    state = optimize_body(mode=mode,
                          config_path=args.config_path,
                          seed_nbr=seed_nbr,
                          input_dir=args.input_dir,
                          output_dir=args.output_dir,
                          num_epochs=args.num_epochs,
                          trials=args.trials,
                          train_mode=args.train_mode,
                          next_epoch=args.next_epoch,
                          seed=args.seed[seed_nbr - args.start_seed_nbr] if args.seed is not None else None,
                          device=device)
    return state


def optimize_main(args, device='cpu'):
    if args.seed is not None:
        assert args.n_seed == len(args.seed)
        # If you specify seed, you need to specify all seeds

    last_seed = args.n_seed + args.start_seed_nbr - 1

    for seed_nbr in range(args.start_seed_nbr, last_seed + 1):

        if args.mode in ['train', 'validation', 'test']:
            optimize_with_args(args, seed_nbr, device)
        elif args.mode == 'train_val_test':
            # Each seed is trained independently; validation selects the best checkpoint;
            # test applies the best checkpoint and saves final metrics.
            state_train = optimize_with_args(args, seed_nbr, device, mode='train')
            if state_train == 0:
                optimize_with_args(args, seed_nbr, device, mode='validation')
                optimize_with_args(args, seed_nbr, device, mode='test')
            else:
                print(f"Training failed for seed {seed_nbr}.")


if __name__ == "__main__":

    parser = argparse.ArgumentParser('pMFM settings')
    parser.add_argument(
        '--mode',
        type=str,
        choices=['train_val_test', 'train', 'validation', 'test'],
        default='train',
    )
    parser.add_argument('--config_path',
                        type=str,
                        required=True,
                        help='The path to config file')
    parser.add_argument(
        '--n_seed',
        type=int,
        default=1,
        help=('Number of random initializations (seeds), run one after another in this process. '
              'To use several seeds, prefer one process per seed (--n_seed 1 --start_seed_nbr N) '
              'so they run in parallel on separate CPU cores; see group_level/README.md.'))
    parser.add_argument('--input_dir',
                        type=str,
                        required=True,
                        help='The directory storing input files, including myelin, rsfc_gradient, SC, FC and FCD_CDF')
    parser.add_argument('--output_dir',
                        type=str,
                        required=True,
                        help='The directory storing the output (parameters, losses and E/I ratio)')
    parser.add_argument('--num_epochs', type=int, default=2, help='The total number of CMA-ES training epochs')
    parser.add_argument('--trials',
                        type=int,
                        default=10,
                        help='The number of trials to select new seeds. If seed is specified, force to be 1.')
    parser.add_argument('--train_mode',
                        type=str,
                        choices=['DELSSOME', 'Euler'],
                        default='DELSSOME',
                        help=('The training mode. Choose from DELSSOME (default, the cost predictor) '
                              'or Euler (direct simulation)'))
    parser.add_argument('--next_epoch',
                        type=int,
                        default=0,
                        help='Resume CMA-ES training from the specified epoch index (0-based index)')
    parser.add_argument(
        '--GPU_index',
        type=int,
        default=-1,
        help=('Which device to run on: -1 (the default) runs on CPU, n runs on cuda:n. '
              'If no GPU is visible, the code falls back to CPU with a message. '
              'A GPU run draws different random numbers from a CPU run, '
              'so it will not match the CPU reference outputs.'))
    parser.add_argument(
        '--seed',
        type=int,
        default=None,
        nargs='+',
        help=('Manually set a random seed for results replication.'
              'If set to None, the function will randomly choose a seed and save it out for future replication.'))
    parser.add_argument('--start_seed_nbr', type=int, default=1, help='The starting seed number')

    args = parser.parse_args()

    device = set_torch_default(args.GPU_index)
    optimize_main(args, device)
