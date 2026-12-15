# Written by Fang Tian, Tianchu Zeng and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""Correlation helpers and PyTorch device and dtype settings for individual-level fits."""

import numpy as np
import torch

from DELSSOME_indiv.CBIG_constants import DEFAULT_DTYPE


# -----------------------------------------------------------------------------
# Numpy helpers ported from the CBIG MATLAB library
# -----------------------------------------------------------------------------


def CBIG_StableAtanh(x, ensure_real=True):
    """
    Numerically stable arctanh — clips inputs to ``[-1+eps, 1-eps]`` so that
    ``arctanh(±1)`` does not yield ``±inf``. Used by :func:`fisher_average`.
    """
    x[x > (1 - np.finfo(float).eps)] = 1 - np.finfo(float).eps
    x[x < (-1 + np.finfo(float).eps)] = -1 + np.finfo(float).eps
    x = np.arctanh(x)
    if not ensure_real:
        x[np.logical_and(np.logical_not(np.isreal(x)),
                         np.real(x) > 0)] = np.arctanh(1 - np.finfo(float).eps)
        x[np.logical_and(np.logical_not(np.isreal(x)),
                         np.real(x) < 0)] = np.arctanh(-1 + np.finfo(float).eps)
    return x


# -----------------------------------------------------------------------------
# Torch port of the CBIG numerical helpers
# -----------------------------------------------------------------------------


def CBIG_corr_torch(s_series, t_series=None):
    """
    Pearson correlations between columns of ``s_series`` (and ``t_series``).

    Used in validity checks on sampled ``wEI`` profiles.
    """
    s_series = s_series - torch.mean(s_series, dim=0)
    s_series = s_series / torch.linalg.norm(s_series, dim=0)
    if t_series is None:
        return torch.matmul(torch.transpose(s_series, 0, 1), s_series)
    t_series = t_series - torch.mean(t_series, dim=0)
    t_series = t_series / torch.linalg.norm(t_series, dim=0)
    return torch.matmul(torch.transpose(s_series, 0, 1), t_series)


# -----------------------------------------------------------------------------
# Torch device / dtype defaults
# -----------------------------------------------------------------------------


def get_device():
    """Return ``torch.device('cuda')`` if a GPU is visible, else ``cpu``."""
    if torch.cuda.is_available():
        device = torch.device("cuda")
    else:
        device = torch.device("cpu")
    return device


def set_torch_default(device=None, dtype=None):
    """Set the default torch device + dtype globally and return them."""
    if device is None:
        device = get_device()
    torch.set_default_device(device)

    if dtype is None:
        dtype = DEFAULT_DTYPE
    torch.set_default_dtype(dtype)
    return device, dtype
