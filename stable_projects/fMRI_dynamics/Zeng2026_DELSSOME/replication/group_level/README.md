# Group-level replication

Reproduces the paper's **group-level** results: the three DELSSOME cost predictors, the Euler-vs-DELSSOME CMA-ES benchmark, and the PNC age-group application.

This is not how you *use* DELSSOME. To fit your own data, start at [../../group_level/README.md](../../group_level/README.md), or at [../../examples/group_level/](../../examples/group_level/) for demos that run in minutes on bundled data. Everything here assumes you hold the full HCP-YA and PNC cohorts and want to re-run the paper's analyses.

```
group_level/
├── CBIG_DELSSOME_group_run.sh                  <- START HERE: [01|02|03|04|all]
├── CBIG_DELSSOME_group_00_setup_env.sh         <- sourced by the others; env + helpers
├── CBIG_DELSSOME_group_01_train_predictors.sh  <- Phase 1: cost predictors
├── CBIG_DELSSOME_group_02_benchmark.sh         <- Phase 2: Euler vs DELSSOME CMA-ES
├── CBIG_DELSSOME_group_03_pnc_age.sh           <- Phase 3: PNC age groups
├── CBIG_DELSSOME_group_04_analysis.sh          <- Phase 4: comparison report
├── config/                                     <- .ini configs
├── scripts/                                    <- Python, called by the scripts above
├── data/                                       <- your cohort data (section 2)
└── outputs/                                    <- everything a run writes
```

---

## 1. Prerequisites

```bash
conda env create -f ../config/CBIG_DELSSOME_python_env.yml
conda activate CBIG_DELSSOME
```

Phase 1 uses a GPU when one is visible and falls back to CPU. Phases 2 and 3 are CPU-only — the CMA-ES entry points force CPU regardless of what is available.

---

## 2. Data layout

Point `DELSSOME_GROUP_DATA_DIR` at a directory with this structure; it defaults to `./data`. The phase scripts check for what they need before starting and stop with the missing path if anything is absent.

```
$DELSSOME_GROUP_DATA_DIR/
├── HCPYA/DK68/                  model-inversion inputs (section 3.2)
│   ├── SC_{train,validation,test}.csv        68 x 68
│   ├── FC_{train,validation,test}.csv        68 x 68
│   ├── FCD_CDF_{train,validation,test}.mat   field FCD_CDF
│   ├── myelin.csv, rsfc_gradient.csv         68 x 1
│   └── SC_EI.csv
├── PNC/age_group/{1..29}/       one folder per age group, same file set, plus
│   └── validation_subject_age.txt            held-out participants' age, in months
├── bootstrap_mats/              {train,val,test}.mat, each with sc_groups (G x 68 x 68),
│                                fc_groups (G x 68 x 68), fcd_cdf_groups (G x bins)
└── param_dataset/{pFIC,pMFM,Hopf}/{train,val,test}/group<N>/
                                 param_save_epoch{0..99}.pth + final_state*.pth
```

Neither cohort is redistributable — both are governed by their providers' Data Use Agreements. [../../group_level/README.md](../../group_level/README.md) §4.2 documents how `bootstrap_mats/` is built from participant data.

`param_dataset/` holds the Euler CMA-ES runs the cost predictors learn from: for each of the 64 / 14 / 13 bootstrap groups, 100 CMA-ES epochs of 100 candidates, i.e. 640k / 140k / 130k `(parameters, ground-truth cost)` samples per circuit model. This suite reads it and does not regenerate it; [../../group_level/README.md](../../group_level/README.md) §4.2 describes how it is made.

---

## 3. The phases

```bash
bash CBIG_DELSSOME_group_run.sh 01     # train the three cost predictors
bash CBIG_DELSSOME_group_run.sh 02     # Euler vs DELSSOME CMA-ES benchmark
bash CBIG_DELSSOME_group_run.sh 03     # PNC age groups
bash CBIG_DELSSOME_group_run.sh 04     # comparison report
bash CBIG_DELSSOME_group_run.sh all    # 01 -> 02 -> 03 -> 04
```

Phase 2 depends on Phase 1 (its DELSSOME arm loads the trained predictor) and Phase 3 on the pFIC predictor. Phase 4 reports on whatever exists and marks the rest incomplete, so it is worth running early.

### 3.1 Phase 1 — cost predictors

Trains one predictor per circuit model on `param_dataset/<model>/`. pFIC uses `CBIG_DELSSOME_predictor_trainer.py`; pMFM and Hopf use `CBIG_DELSSOME_finetuner.py`, whose configs set `finetuning = False` so they too train from scratch (This is because we found that training from scratch gave better loss). All three share one training configuration — 30 epochs, batch 256, ExponentialLR γ = 0.98 — and one learning-rate selection protocol: the same grid was swept for every model and the value with the lowest validation loss kept. That is **lr 1e-3 for pFIC and Hopf, and lr 1e-4 for pMFM**. The configs record the selected value, so Phase 1 trains once per model rather than re-running the sweep.

* **Outputs**: `outputs/predictors/<model>/predictor_model.pth`, and `predictor_record/predictor_record.pth` — the per-test-group MSE and predicted-vs-ground correlation tables the Phase 1 check reads
* **Check**: test-set MSE and predicted-vs-ground correlation against the published predictor. Best validation loss is not compared: it varies a lot between runs of the same configuration (each released predictor is the best of several runs), while test performance is stable.
* **Cost**: about 3 h per model on one RTX 3090

### 3.2 Phase 2 — Euler vs DELSSOME CMA-ES benchmark

The HCP-YA test participants are split into model-inversion train / validation / test sets (57 / 56 / 56); SC, RSFC gradient and T1w/T2w ratio come from the 680 predictor -training participants and stay fixed. The search runs 100 CMA-ES epochs of 100 candidates; the best candidate per epoch goes to validation, and the best of those to test.

The two arms differ **only** in how the training search scores a candidate — Euler integration, or one forward pass through the cost predictor. Validation and test use Euler integration in both arms, with the cost averaged over 3 simulations, so every reported cost comes from simulating the circuit model.

Run one model, one arm, one repetition at a time:

```bash
bash CBIG_DELSSOME_group_02_benchmark.sh pFIC euler 7
```

* **Matrix**: 3 models × 2 arms × 50 repetitions = 300 independent runs
* **Outputs**: `outputs/benchmark/<model>/<arm>/{train,validation,test}/seed<n>/`
* **Check**: per-arm mean total cost and the two-sample t-test between arms
* **Cost**: per Euler run, 5–6 h for pMFM, 7–9 h for pFIC and 23–24 h for Hopf; a DELSSOME run takes under 20 min

### 3.3 Phase 3 — PNC age groups (pFIC only)

Cross-dataset generalization: the HCP-YA predictor is applied to PNC **without any retraining or fine-tuning**. PNC has no diffusion data or T1w/T2w ratio, so SC, the RSFC gradient and myelin come from HCP-YA and travel with each group folder.

Participants are sorted by age into 29 groups of 30–31, with 15 per group held out for validation. Each group runs 50 CMA-ES epochs from 5 random initializations; the resulting 250 candidates are scored on the validation participants by Euler integration, and the best one produces the E/I map.

```bash
bash CBIG_DELSSOME_group_03_pnc_age.sh delssome 12
```

All 5 initializations run in one job, because the E/I step pools their 250 candidates; the E/I map is saved as `EI_ratio/seed5.pth`.

* **Matrix**: 2 arms × 29 age groups = 58 runs
* **Outputs**: `outputs/pnc_age/<arm>/group<n>/EI_ratio/seed5.pth`
* **Check**: E/I falls with age under both arms, and the arms agree
* **Cost**: up to 10 h per group for the Euler arm

### 3.4 Phase 4 — report

Prints the replicated statistics beside the published ones and writes `outputs/report/{summary.txt,benchmark.csv,pnc_age.csv}`.

### 3.5 Running the checks directly

The scripts in `scripts/` are what the phases call, and each one also runs on its own with no arguments — useful for re-reading results without re-running a phase:

```bash
python scripts/CBIG_DELSSOME_group_check_predictors.py   # Phase 1 verdict
python scripts/CBIG_DELSSOME_group_check_benchmark.py    # Phase 2 verdict
python scripts/CBIG_DELSSOME_group_check_pnc.py          # Phase 3 verdict
python scripts/CBIG_DELSSOME_group_analysis.py           # Phase 4 report, printed only
python scripts/CBIG_DELSSOME_group_export_results.py     # the CSV tables of section 3.6
```

### 3.6 Exporting your results

A full run writes about 8.6 GB under `outputs/`. `CBIG_DELSSOME_group_export_results.py` distils it into five CSV tables of about 1 MB:

```bash
python scripts/CBIG_DELSSOME_group_export_results.py     # -> outputs/export/
```

| Table | Rows | One row per |
| --- | --- | --- |
| `predictors.csv` | 117 | model × held-out test group (1–13) × cost term: test-set MSE and predicted-vs-ground correlation |
| `benchmark.csv` | 300 | model × arm × repetition: the three test-split cost terms and `total_cost`, their sum |
| `benchmark_params.csv` | 300 | the same runs: the fitted parameter vector |
| `pnc_ei_ratio.csv` | 58 | arm × PNC age group: mean age, `mean_cortical_ei`, and the E/I ratio per region (`roi001`–`roi068`) |
| `pnc_params.csv` | 58 | the same runs: the fitted parameter vector |

A parameter vector has 205 columns, `param001`–`param205`, in the optimizer's order. Only the first two blocks differ by model:

| Columns | pFIC | pMFM | Hopf |
| --- | --- | --- | --- |
| `param001`–`param068` | `wEE`, recurrent excitatory strength | `w`, recurrent strength | `a`, bifurcation parameter |
| `param069`–`param136` | `wEI`, excitatory→inhibitory strength | `I`, external input current | `omega`, intrinsic frequency |
| `param137` | `G`, global coupling | `G` | `G` |
| `param138`–`param205` | `sigma`, noise amplitude | `sigma` | `sigma` |

Regions are in the order of `data/HCPYA/DK68/SC_*.csv`.

The published values are in the paper's Source Data: per-repetition benchmark costs in sheets `Fig2_pFIC`, `Fig3_pMFM` and `Fig3_Hopf`, predicted vs ground-truth cost in `ExtFig1`, and the PNC per-group mean E/I ratio in `ExtFig2cd_meanEI`. The check scripts above give the pass/fail verdict on each published claim.

### 3.7 Where the scripts look

`--output_dir` and `--data_dir` default to the `outputs/` and `data/` directories beside `scripts/`, so the layout in section 2 is all they need. An exported `$DELSSOME_GROUP_OUT_DIR` / `$DELSSOME_GROUP_DATA_DIR` overrides that default, and an explicit flag overrides both; each script echoes the two directories it resolved to before it reports anything. The four check and report scripts read results and never write any, apart from `CBIG_DELSSOME_group_analysis.py --report_dir <dir>`, which is how Phase 4 produces its CSV tables, and `CBIG_DELSSOME_group_export_results.py --export_dir <dir>`. Each check exits non-zero when a claim fails or a run is missing.

---

## 4. What "replication" means here

Each run draws its own random seed and saves it with its results, and floating-point results vary with CPU, maths library, GPU model and thread count, so individual runs may differ from the paper's if any underlying stuff is different. What should reproduce is the aggregate: neither benchmark arm significantly outperforming the other, and E/I ratio decreasing with age in PNC under both arms. The check scripts test exactly those claims. They fail on a broken conclusion or a missing run, and only warn on drift in the underlying means.

The `config/*.ini` files use `@DATA_DIR@` and `@OUTPUT_DIR@` tokens. Each phase renders a copy with the tokens substituted into `outputs/config/`, so every run leaves behind the exact configuration it used. Edit the files in `config/`, not the rendered copies.

---

## 5. Cost, and running on a cluster

Every run is independent, so `CBIG_DELSSOME_group_run.sh` running them one after another takes days. On a cluster, submit one job per run, with whatever scheduler you have. Each job runs one command:

| Phase | Jobs | Each job runs | Time per job | Request per job |
| --- | --- | --- | --- | --- |
| 1 predictors | 3 | `CBIG_DELSSOME_group_01_train_predictors.sh <model>` | ~3 h | 1 GPU, 48 GB, 24 h |
| 2 benchmark, Euler arm | 150 | `CBIG_DELSSOME_group_02_benchmark.sh <model> euler <seed_nbr>` | 5–6 h (pMFM), 7–9 h (pFIC), 23–24 h (Hopf) | 1 CPU core, 8 GB, 48 h (Hopf: 96 h) |
| 2 benchmark, DELSSOME arm | 150 | `CBIG_DELSSOME_group_02_benchmark.sh <model> delssome <seed_nbr>` | under 20 min | 1 CPU core, 8 GB, 48 h (Hopf: 96 h) |
| 3 PNC | 58 | `CBIG_DELSSOME_group_03_pnc_age.sh <arm> <group>` | up to 10 h | 1 CPU core, 4 GB, 24 h |
| 4 report | — | `CBIG_DELSSOME_group_run.sh 04`, no job needed | seconds | — |

`<model>` is `pFIC`, `pMFM` or `Hopf`, `<arm>` is `euler` or `delssome`, `<seed_nbr>` is the repetition number, 1 to 50, and `<group>` runs from 1 to 29. For example, the 300 phase-2 commands are:

```bash
for model in pFIC pMFM Hopf; do for arm in euler delssome; do for n in $(seq 1 50); do
    echo "bash $(pwd)/CBIG_DELSSOME_group_02_benchmark.sh ${model} ${arm} ${n}"
done; done; done
```

Phase 1 has to finish before phases 2 and 3 start, because their DELSSOME arms load its predictors. The requested walltimes are well above the measured times on purpose: a job killed at the walltime limit leaves no result and has to be repeated from scratch (section 5.1). If you export `DELSSOME_GROUP_DATA_DIR` or `DELSSOME_GROUP_OUT_DIR`, make sure the jobs see the same values.

A run is finished when its result file exists, so after a batch, resubmit only the runs that have none:

* Phase 1: `outputs/predictors/<model>/predictor_model.pth`
* Phase 2: `outputs/benchmark/<model>/<arm>/test/seed<seed_nbr>/test_results.pth`
* Phase 3: `outputs/pnc_age/<arm>/group<group>/EI_ratio/seed5.pth`

### 5.1 Clearing outputs before a re-run

Delete a run's output directories before you repeat it. The CMA-ES entry points do not resume on their own (that needs `--next_epoch`, which the phase scripts never pass): a repeat starts a new search and overwrites each file as it gets there. Files it does not reach stay behind. If the repeat fails, an old `test_results.pth` left in place makes the run look finished, and in a PNC age group the old validation results of an initialization get pooled with the new ones. The log is overwritten anyway, but you can delete it too:

```bash
# one benchmark run: Hopf, DELSSOME arm, seed_nbr 50
rm -rf outputs/benchmark/Hopf/delssome/{train,validation,test}/seed50
rm -f  outputs/logs/benchmark/Hopf/delssome/seed50.log

# one PNC age group, all 5 initializations: DELSSOME arm, group 7
rm -rf outputs/pnc_age/delssome/group7 outputs/logs/pnc_age/delssome/group7.log

# one cost predictor, to retrain it
rm -rf outputs/predictors/pFIC outputs/logs/predictors/pFIC.log
```

A PNC age group is deleted whole because its `val_best/` and `EI_ratio/` pool all five initializations; removing one of them would leave those stale.

Budget about 10 GB under `outputs/`; a complete run of all four phases measured 8.6 GB — 5.9 GB of Phase 2, 2.7 GB of Phase 3, and the rest logs and predictors. To start a phase fresh, delete its subfolder and its logs:

```bash
rm -rf outputs/benchmark/Hopf outputs/logs/benchmark/Hopf
```

---

## 6. Out of scope

The paper's supplementary group-level analyses are not covered for now: the Yan-100 parcellation, the r_E = 0.41 Hz variant, `--val_by_dl` (validating with the predictor as well), the PNC cognitive-performance groups, and the simulation-based-inference benchmark.
