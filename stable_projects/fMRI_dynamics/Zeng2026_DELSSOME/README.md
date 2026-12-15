# DELSSOME: DEep Learning for Surrogate Statistics Optimization in MEan field modeling

## References

Zeng, T., Tian, F., Zhang, S., Li, X., Tan, A. P., Larsen, B., ... & Yeo, B. T. T. (2026). [Optimizing biophysical large-scale brain circuit models with deep neural networks](https://www.nature.com/articles/s41592-026-03292-7). _Nature Methods_.

The circuit models implemented here (see [Supported circuit models](#supported-circuit-models)):

- **pFIC**: Zhang, S., Larsen, B., Sydnor, V. J., Zeng, T., An, L., Yan, X., ... & Yeo, B. T. (2024). In vivo whole-cortex marker of excitation-inhibition ratio indexes cortical maturation and cognitive ability in youth. _Proceedings of the National Academy of Sciences_, 121(23), e2318641121.
- **pMFM**: Kong, X., Kong, R., Orban, C., Wang, P., Zhang, S., Anderson, K., ... & Yeo, B. T. (2021). Sensory-motor cortices shape functional connectivity dynamics in the human brain. _Nature Communications_, 12(1), 6373.
- **Hopf**: Ponce-Alvarez, A., & Deco, G. (2024). The Hopf whole-brain model and its linear approximation. _Scientific Reports_, 14(1), 2615.

---

> **Stand-alone repository.** A self-contained copy of this project — including the `data/` training matrices and every file under `pretrained_models/`, which exceed this repository's 1 MB per-file limit and are therefore not committed here — is available at **https://github.com/TianCZeng/DELSSOME**. Clone that if you want everything in one place; otherwise see [Data](#data) below for what to download and where to put it.

Estimating the excitation/inhibition (E/I) ratio of the human cortex requires inverting a biophysical circuit model — searching for the model parameters whose simulated fMRI best matches real fMRI. The search is expensive because scoring a single candidate parameter set means numerically integrating the model. DELSSOME replaces that integration with a transformer that **predicts** the FC+FCD cost directly from the parameters, making each evaluation ~2000× faster and the overall optimization ~50× faster.

This repository releases two pipelines. **The difference between them is the first thing to understand:**

|                             | Group-level                                      | Individual-level                             |
| --------------------------- | ------------------------------------------------ | -------------------------------------------- |
| **What it estimates** | One E/I ratio map for a*group* of participants | One E/I ratio map**per participant**   |
| **What it fits to**   | **Group-averaged** FC and FCD CDF          | **Individual-specific** FC and FCD CDF |
| **Where**             | [group_level/](group_level/)                      | [indiv_level/](indiv_level/)                  |
| **Circuit models**    | pFIC, pMFM, Hopf                                 | pFIC                                         |
| **Extras**            | —                                               | GAMLSS normative lifespan trajectories       |

> **Looking for a pFIC (or pMFM) implementation that does not need a GPU?** This repository contains Euler simulators of the pFIC model (Zhang et al., 2024, _PNAS_) and the pMFM model (Kong et al., 2021, _Nature Communications_) that run on **CPU or GPU**. The original releases of both require a CUDA GPU. A Hopf model (Ponce-Alvarez & Deco, 2024, _Scientific Reports_) is included on the same footing. The DELSSOME predictor is optional: every model can be fitted by Euler simulation alone. Details under [Supported circuit models](#supported-circuit-models).

## Which part do I want?

| If you want to…                                                           | Go to                                                                                                                   |
| -------------------------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------- |
| **Get an E/I ratio for your own subjects** (the most common request) | [examples/indiv_level/](examples/indiv_level/), then [indiv_level/README.md](indiv_level/README.md) §4                   |
| **Run pFIC or pMFM on a CPU** (the original releases need a GPU), with or without DELSSOME | per-participant pFIC: [examples/indiv_level/](examples/indiv_level/); group-level pFIC or pMFM: [examples/group_level/](examples/group_level/) with `--train_mode Euler` |
| Fit a normative lifespan E/I trajectory to a cohort                        | [indiv_level/GAMLSS/](indiv_level/GAMLSS/)                                                                               |
| Invert a group-level model (pFIC, pMFM or Hopf), with or without DELSSOME  | [examples/group_level/](examples/group_level/), then [group_level/README.md](group_level/README.md)                       |
| Train your own DELSSOME cost predictor — rarely needed, since the release ships pretrained ones | [group_level/README.md](group_level/README.md) §4 (group) or [indiv_level/README.md](indiv_level/README.md) §7 (individual) |
| Reproduce the paper's group-level results (needs the full cohorts)         | [replication/group_level/README.md](replication/group_level/README.md)                                                   |
| Reproduce the paper's individual-level results and lifespan trajectory      | [replication/indiv_level/README.md](replication/indiv_level/README.md)                                                   |

The single most common task has a single command. Given a functional-connectivity matrix and an FCD cumulative distribution function for one subject:

```bash
cd indiv_level && export PYTHONPATH=$PWD
python -m scripts.CBIG_DELSSOME_indiv_estimate_EI \
    --fc my_data/sub-01_FC.csv --fcd-cdf my_data/sub-01_FCD_CDF.csv \
    --tr 2.0 --scan-length 600 \
    --out-dir results/sub-01
```

which writes `results/sub-01/EI_ratio.csv` — one row per cortical region. See [indiv_level/README.md](indiv_level/README.md) for the input/output specification, and [examples/indiv_level/](examples/indiv_level/) for a runnable version on bundled data.

## Overview

Instead of numerically integrating a candidate parameter set to find out how realistic the resulting dynamics are, DELSSOME trains a deep neural network to predict the **FC+FCD cost** — the surrogate statistics that quantify agreement between simulated and empirical fMRI — directly from the parameters.

DELSSOME does not change the optimizer. The CMA-ES search is identical either way; what changes is how each candidate parameter set is **evaluated** — a single forward pass of the cost predictor instead of Euler integration of the circuit model. Following the paper, only the training stage uses the predictor: validation and test always evaluate by Euler simulation, so the parameter set you end up with has been verified by honest simulation. That also means the total wall-clock time per subject is minutes to hours, not seconds.

### Supported circuit models

| Model    | Description                            | Model paper                                                          | Group-level script                 | Individual-level | Hardware   |
| -------- | -------------------------------------- | -------------------------------------------------------------------- | ---------------------------------- | ---------------- | ---------- |
| **pFIC** | Parametric Feedback Inhibition Control | Zhang et al., 2024, _PNAS_ (original code GPU-only)                  | `CBIG_DELSSOME_CMAES_main_pFIC.py` | yes              | CPU or GPU |
| **pMFM** | Parametric Mean-Field Model            | Kong et al., 2021, _Nature Communications_ (original code GPU-only)  | `CBIG_DELSSOME_CMAES_main_pMFM.py` | no               | CPU or GPU |
| **Hopf** | Hopf Bifurcation Model                 | Ponce-Alvarez & Deco, 2024, _Scientific Reports_ (no earlier release from our lab) | `CBIG_DELSSOME_CMAES_main_Hopf.py` | no               | CPU or GPU |

**Using this repository as a CPU-capable pFIC, pMFM or Hopf implementation.** The original pFIC and pMFM code from our lab was written for CUDA GPUs and does not run without one. The simulators here implement the same models, and we verified that they reproduce the results of the original implementations. The Hopf simulator follows Ponce-Alvarez and Deco (2024) and has no earlier release from our lab. Run any of the three on CPU or GPU, with or without the DELSSOME predictor: the group-level scripts fit by simulation alone with `--train_mode Euler`, and the individual-level script does so whenever `--delssome-ckpt` is not given.

Optimization is CMA-ES (Covariance Matrix Adaptation Evolution Strategy), scoring candidates in either `Euler` mode (direct simulation) or `DELSSOME` mode (the cost predictor).

**If you do have a GPU**, `--GPU_index n` moves the group-level fit to `cuda:n`. On a GPU, an Euler simulation's run time depends on the number of time steps, not on how many simulations run together. So the *training* search, which simulates a whole population of candidate parameter sets at once, runs several times faster, and the *test* phase, which simulates only the best candidate, runs slower. *Validation* simulates one candidate per epoch, so it is slower after a few epochs and faster after many. A full `--mode train_val_test` is worth putting on a GPU; a test-only re-run is not. A GPU run also does not reproduce a CPU one: it draws different random numbers, so it is a different valid run, not a drifted one. [group_level/README.md](group_level/README.md) §2.2 has the measured timings and the reasons.

All released models and pretrained predictors use **DK68** — the 68 cortical regions of the Desikan–Killiany atlas (Desikan et al., 2006). A 100-region alternative is reported in the paper's supplement, but no pretrained predictor is released for it.

## Directory structure

Relative to the folder holding this README:

```
├── README.md                  # this file
├── group_level/               # group-level pipeline (pFIC, pMFM, Hopf)
│   ├── models/                # circuit models + DELSSOME predictor architecture
│   ├── process/               # data preprocessing and dataset classes
│   └── utils/                 # FC/FCD and parameter helpers
├── indiv_level/               # individual-level pipeline (pFIC)
│   ├── DELSSOME_indiv/        # Python package (model, predictor, CMA-ES, datasets)
│   ├── scripts/               # CLI entry points -- start with estimate_EI
│   ├── configs/               # INI configs
│   ├── group_maps/            # HCP-YA group SC / myelin / gradient (default inputs)
│   └── GAMLSS/                # normative lifespan trajectories (R)
├── examples/                  # runnable demos for BOTH pipelines  <- start here
│   ├── group_level/
│   └── indiv_level/
├── unit_tests/                # regression tests
├── replication/               # reproduce the published results (needs the full cohorts)
│   ├── group_level/           # the four-phase group-level suite + reference numbers
│   ├── indiv_level/           # the five-phase individual-level suite + reference numbers
│   └── config/                # conda env + tested-environment record
├── data/                      # group-level predictor training data      [see Data]
└── pretrained_models/         # pretrained cost predictors               [see Data]
    ├── group_level/           # pFIC / pMFM / Hopf predictors (.pth)
    └── indiv_level/           # individual-level pFIC predictor (.ckpt)
```

## Data

This repository ships the code plus lightweight examples only. Files larger than this repository's 1 MB per-file limit are **not committed here**:

| Not committed here | Needed by |
|---|---|
| `data/bootstrap_mats/`, `data/param_dataset/` | `CBIG_DELSSOME_predictor_train_example.sh` |
| `pretrained_models/group_level/` | `CBIG_DELSSOME_CMAES_{pFIC,pMFM,Hopf}_DL_example.sh` |
| `pretrained_models/indiv_level/pFIC_DK68_predictor.ckpt` | the DELSSOME-accelerated part of `CBIG_DELSSOME_indiv_EI_example.sh` (optional) |

Take them from the stand-alone repository linked at the top of this page (**https://github.com/TianCZeng/DELSSOME**) and place them at the same relative paths.

Everything else runs out of the box. In particular the individual-level example produces E/I ratios with pure Euler integration, which needs no predictor at all — the download only adds the accelerated variant. Inside CBIG, `unit_tests/` instead source their heavy data from `$CBIG_TESTDATA_DIR/stable_projects/fMRI_dynamics/Zeng2026_DELSSOME/` (see `unit_tests/README.md`).

### Example data provenance

**No empirical or otherwise access-controlled data is distributed in this repository.** Every bundled example input is synthetic:

- `examples/indiv_level/input/` — the four `sub-000` … `sub-003` FC matrices, FCD CDFs, group SC, myelin and RSFC-gradient maps, and demographics are a deterministic function of `numpy.random.default_rng(42)`. Subject IDs are loop counters, not de-identified real identifiers.
- `examples/indiv_level/input/gamlss_input.csv` and `gamlss_new_cohort.csv` — synthesised by `indiv_level/GAMLSS/CBIG_generate_fake_gamlss_data.py`, with `fake-NNNN` IDs.
- `examples/group_level/input/` — group-level demo matrices, not traceable to any participant.

Because the inputs are synthetic, the numbers the examples produce are **not scientific results**. They exist to show that the pipeline runs and to detect regressions.

Empirical data are governed by the original dataset providers' Data Use Agreements and are not redistributed here. The pretrained predictors contain network weights and architecture hyper-parameters only; they were sanitised before release to strip the optimizer state and the absolute filesystem paths that PyTorch Lightning embeds in checkpoints.

## Environment setup

For the **group-level** pipeline:

```bash
conda env create -f replication/config/CBIG_DELSSOME_python_env.yml
conda activate CBIG_DELSSOME
```

This installs Python 3.12, PyTorch 2.5.1 (CUDA 12.4), and all dependencies.

For the **individual-level** pipeline, use [indiv_level/environment.yml](indiv_level/environment.yml), which additionally pulls in R + `r-gamlss` for the lifespan fit:

```bash
conda env create -f indiv_level/environment.yml
conda activate CBIG_DELSSOME_indiv
```

Either installation may take a few minutes.

## Quick start

```bash
# individual-level: your own FC / FCD-CDF -> per-region E/I ratio
bash examples/indiv_level/CBIG_DELSSOME_indiv_EI_example.sh

# group-level: CMA-ES inversion of the pFIC model
bash examples/group_level/scripts/CBIG_DELSSOME_CMAES_pFIC_example.sh
```

See [examples/README.md](examples/README.md) for all demos and their run times.

## Code Release

### Download stand-alone repository

Since the whole Github repository is too big, we provide a stand-alone version of only this project and its dependencies. The stand-alone repository additionally carries the `data/` training matrices and the `pretrained_models/` checkpoints, which exceed this repository's per-file size limit and are therefore not committed here. To download this stand-alone repository, visit this link: [https://github.com/TianCZeng/DELSSOME](https://github.com/TianCZeng/DELSSOME)

### Download whole repository

If you want to use the code from our lab's other stable projects (other than Zeng2026_DELSSOME), you would want to download the whole CBIG repository.

- To download the version of the code that was last tested, you can either

    - visit this link: [https://github.com/ThomasYeoLab/CBIG/releases/tag/v0.41.1-Zeng2026_DELSSOME_updates](https://github.com/ThomasYeoLab/CBIG/releases/tag/v0.41.1-Zeng2026_DELSSOME_updates)

    or

    - run the following command, if you have Git installed

    ```
    git checkout -b Zeng2026_DELSSOME v0.41.1-Zeng2026_DELSSOME_updates
    ```

## Updates

- Release v0.41.1 (15/12/2026): Replace bioRxiv article with the published version for the reference; remove unused code from the individual-level pipeline
- Release v0.38.0 (04/08/2026): Initial release of Zeng2026_DELSSOME

## License

This project is released under the MIT License, see [https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md](https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md).

## Bugs and questions

Please contact Tianchu Zeng (tianchuzeng@gmail.com), Fang Tian (tianfang2001@gmail.com), or Prof. Thomas Yeo (yeoyeo02@gmail.com)
