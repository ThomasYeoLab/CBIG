# Written by Fang Tian, Tianchu Zeng and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Project-wide constants and default paths.

Every path is read from a ``DELSSOME_*`` environment variable and falls back to a
folder inside ``indiv_level/``. Only the predictor-training tools
(``CBIG_DELSSOME_indiv_cmaes.py``, the predictor trainer and tester) read
``DATA_DIR``, ``LOG_DIR`` and ``TMP_DIR``; ``CBIG_DELSSOME_indiv_estimate_EI.py``
takes explicit file paths instead.
"""

import os
import torch

# --------------------------------------------------------------------------- #
# Paths
# --------------------------------------------------------------------------- #
# ``indiv_level/`` directory (parent of ``DELSSOME_indiv/``).
_CODE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

#: Top-level project directory; the defaults below hang off it.
#: Override by exporting ``DELSSOME_PROJECT_DIR`` before importing the package.
PROJECT_DIR = os.environ.get("DELSSOME_PROJECT_DIR", _CODE_DIR)

CONFIG_DIR = os.environ.get("DELSSOME_CONFIG_DIR", os.path.join(PROJECT_DIR, "configs"))
DATA_DIR = os.environ.get("DELSSOME_DATA_DIR", os.path.join(PROJECT_DIR, "data"))
LOG_DIR = os.environ.get("DELSSOME_LOG_DIR", os.path.join(PROJECT_DIR, "logs"))
TMP_DIR = os.environ.get("DELSSOME_TMP_DIR", os.path.join(PROJECT_DIR, "tmp"))

# Group SC, myelin and RSFC gradient shared by every participant, as
# ``<GROUP_MAP_DIR>/<atlas>/{SC, myelin, rsfc_gradient}.csv``. Defaults to the
# HCP-YA DK68 maps shipped in ``indiv_level/group_maps/``, which the released
# predictor was trained with.
GROUP_MAP_DIR = os.environ.get("DELSSOME_GROUP_MAP_DIR", os.path.join(_CODE_DIR, "group_maps"))

# --------------------------------------------------------------------------- #
# Parcellation
# --------------------------------------------------------------------------- #
NUM_ROI = 68  # Desikan-Killiany cortical parcellation, minus 4 ignored ROIs
ATLAS_TO_N_ROI = {"DK68": 68}

# --------------------------------------------------------------------------- #
# Optimisation phases
# --------------------------------------------------------------------------- #
#: Maps a current phase to the previous phase whose best parameters we
#: bootstrap from. ``train -> train`` because the first phase has no parent.
PREV_PHASE = {"train": "train", "val": "train", "test": "val"}

# --------------------------------------------------------------------------- #
# Numerical
# --------------------------------------------------------------------------- #
#: Default torch dtype used throughout. Float64 to keep the Euler integration
#: numerically stable; cast to float32 for the deep-learning training pipeline.
DEFAULT_DTYPE = torch.float64
