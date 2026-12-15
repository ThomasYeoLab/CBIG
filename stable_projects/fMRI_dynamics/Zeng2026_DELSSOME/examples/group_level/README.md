# Group-level DELSSOME — examples

Demo input data, configuration files and reference outputs for the group-level pipeline ([../../group_level/](../../group_level/)). For the individual-level demos see [../indiv_level/](../indiv_level/).

The reference outputs were generated with **CPU only**. To replicate them exactly, use the same Python package versions — pinned in [../../replication/config/CBIG_DELSSOME_python_env.yml](../../replication/config/CBIG_DELSSOME_python_env.yml):

```
conda env create -f ../../replication/config/CBIG_DELSSOME_python_env.yml
conda activate CBIG_DELSSOME
```

The installation may take a few minutes.

The three **Euler** examples (pFIC, pMFM, Hopf) run out of the box from the inputs committed under `input/`. The three **DELSSOME** examples (`..._pFIC_DL_...`, `..._pMFM_DL_...`, `..._Hopf_DL_...`) and the **predictor-training** example additionally need the pretrained cost predictors / training matrices, which exceed this repository's 1 MB per-file limit and are not committed here — obtain them from the stand-alone public repository (**https://github.com/TianCZeng/DELSSOME**) and place them at `../../pretrained_models/` and `../../data/`. For CBIG unit tests they are staged automatically from `$CBIG_TESTDATA_DIR` (see `../../unit_tests/README.md`).

## Usage

The seven demo scripts live in `scripts/`. Each one activates the `CBIG_DELSSOME` conda environment, runs the pipeline, and then invokes its checker to diff the result against `reference_output/` — so every example doubles as a regression test, and a non-zero exit means a regression.

Between them they cover all three circuit models in both engines: `Euler` integrates the model directly and needs no predictor, `DELSSOME` scores candidates with a pretrained cost predictor instead.

All run times were measured on a single core of an **AMD EPYC 9555** (64-core, 3.20 GHz, 256 MB cache, 360 W, 12-channel DDR5-6000); your hardware will differ.

* `CBIG_DELSSOME_CMAES_pFIC_example.sh`

  ```
  cd /path/to/examples/group_level/scripts
  bash CBIG_DELSSOME_CMAES_pFIC_example.sh
  ```

  Runs **pFIC** parameter optimization with CMA-ES in **Euler mode** (no deep-learning cost predictor needed) and saves results under `examples/group_level/output/pfic/`, which is created on first run. See [../../group_level/README.md](../../group_level/README.md) for the output-file format.

  Typical run time: about **2 minutes** on a single CPU.

* `CBIG_DELSSOME_CMAES_pFIC_DL_example.sh`

  ```
  cd /path/to/examples/group_level/scripts
  bash CBIG_DELSSOME_CMAES_pFIC_DL_example.sh
  ```

  Runs **pFIC** parameter optimization with CMA-ES in **DELSSOME mode**, where a pretrained deep-learning cost predictor scores each candidate parameter set in one forward pass instead of Euler-integrating the model. Requires `pretrained_models/group_level/pFIC_DK68_predictor.pth` (DK68 = the 68 cortical regions of the Desikan–Killiany atlas). Results go to `examples/group_level/output/pfic_dl/`.

  Typical run time: **under a minute** on a single CPU.

* `CBIG_DELSSOME_CMAES_Hopf_example.sh`

  ```
  cd /path/to/examples/group_level/scripts
  bash CBIG_DELSSOME_CMAES_Hopf_example.sh
  ```

  Runs **Hopf bifurcation model** parameter optimization with CMA-ES in **Euler mode** and saves results under `examples/group_level/output/hopf/`.

  Typical run time: about **5 minutes** on a single CPU.

* `CBIG_DELSSOME_CMAES_pMFM_example.sh`

  ```
  cd /path/to/examples/group_level/scripts
  bash CBIG_DELSSOME_CMAES_pMFM_example.sh
  ```

  Runs **pMFM** parameter optimization with CMA-ES in **Euler mode** and saves results under `examples/group_level/output/pmfm/`. Like the pFIC and Hopf Euler examples it runs from the committed `input/` alone — no predictor needed.

  Typical run time: about **5 minutes** on a single CPU.

* `CBIG_DELSSOME_CMAES_pMFM_DL_example.sh`

  ```
  cd /path/to/examples/group_level/scripts
  bash CBIG_DELSSOME_CMAES_pMFM_DL_example.sh
  ```

  The same pMFM optimization in **DELSSOME mode**, where the pretrained cost predictor replaces the Euler integration during the search. Requires `pretrained_models/group_level/pMFM_DK68_predictor.pth`. Results go to `examples/group_level/output/pmfm_dl/`.

  Typical run time: **under a minute** on a single CPU — compare it with the 5 minutes above for what the predictor buys you.

* `CBIG_DELSSOME_CMAES_Hopf_DL_example.sh`

  ```
  cd /path/to/examples/group_level/scripts
  bash CBIG_DELSSOME_CMAES_Hopf_DL_example.sh
  ```

  The same Hopf optimization in **DELSSOME mode**. Requires `pretrained_models/group_level/Hopf_DK68_predictor.pth`. Results go to `examples/group_level/output/hopf_dl/`.

  Typical run time: **under a minute** on a single CPU.

* `CBIG_DELSSOME_predictor_train_example.sh`

  ```
  cd /path/to/examples/group_level/scripts
  bash CBIG_DELSSOME_predictor_train_example.sh
  ```

  Trains a DELSSOME cost predictor from scratch on a small subset of the data — **2 groups per split** and **10 data epochs per group**, reduced from the paper's 64 / 14 / 13 groups and 100 epochs. The trained model lands in `examples/group_level/output/predictor/predictor_1/`.

  Here a **split** is the train / validation / test partition of *participants*, and a **group** is one sample of 50 participants drawn within a split, from which group-averaged SC, FC and FCD-CDF are computed. [../../group_level/README.md](../../group_level/README.md) explains both terms, and documents how to prepare `data/bootstrap_mats/` for your own cohort.

  Typical run time: about **1 minute** on a single CPU.

  Unlike the CMA-ES checkers, which require agreement to 1e-6 on the summed absolute difference, this example's checker allows 1e-2 on `mse_mean`: network training goes through BLAS matrix products, which are not bit-reproducible across BLAS versions or CPU/CUDA dispatch.

One entry point has a config but no demo script of its own: `CBIG_DELSSOME_finetuner.py` uses `config/example_finetune_pFIC.ini`, which expects the predictor-training example to have run first so it has a checkpoint to load.

## Layout

```
examples/group_level/
├── README.md                        <- this file
├── scripts/                         <- the seven demo shell scripts
├── config/                          <- example .ini configs
├── input/                           <- demo SC / FC / FCD-CDF / myelin / gradient
├── reference_output/                <- reference snapshots for the checkers
├── CBIG_DELSSOME_check_*.py         <- one checker per demo
└── output/                          <- created at run time (gitignored)
```

To re-run cleanly, `rm -rf output/`. `input/` and `reference_output/` are read-only release artefacts.
