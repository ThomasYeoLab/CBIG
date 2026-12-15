# Individual-level replication

Reproduces the paper's **individual-level** results: the DELSSOME cost predictor trained across 12 datasets, the Euler-vs-DELSSOME comparison on each dataset's 20 held-out test participants and on two out-of-distribution datasets, the E/I ratio of all 12,005 participants, and the GAMLSS normative lifespan trajectory.

This folder is not for applying DELSSOME to your own data. To get an E/I ratio for your own participants, start at [../../indiv_level/README.md](../../indiv_level/README.md), or at [../../examples/indiv_level/](../../examples/indiv_level/) for examples that run in minutes on included data. Everything here assumes you have the cohort data and want to re-run the paper's analyses.

```
indiv_level/
├── CBIG_DELSSOME_indiv_run.sh                   <- main script: [euler|01|02|03|04|05|all]
├── CBIG_DELSSOME_indiv_00_setup_env.sh          <- loaded by the other scripts: paths and shared functions
├── CBIG_DELSSOME_indiv_01_train_predictor.sh    <- Phase 1: the cost predictor
├── CBIG_DELSSOME_indiv_02_benchmark.sh          <- Phase 2: Euler vs DELSSOME (Fig. 4, S8)
├── CBIG_DELSSOME_indiv_03_apply.sh              <- Phase 3: all 12,005 participants
├── CBIG_DELSSOME_indiv_04_gamlss.sh             <- Phase 4: normative trajectory (Figs. 5-6)
├── CBIG_DELSSOME_indiv_05_analysis.sh           <- Phase 5: export, check, report
├── CBIG_DELSSOME_indiv_euler_ground_truth.sh    <- generates the phase-1 input (section 2.2)
├── config/                                      <- 14 .ini configs, hyper-parameters, GAMLSS families
├── scripts/                                     <- Python, called by the scripts above
├── data/                                        <- your cohort data (section 2)
├── cmaes/                                       <- Euler ground truth (input), DELSSOME fits (output)
└── outputs/                                     <- predictor, exports, report, job logs
```

---

## 0. The whole run, in order

Below is the whole pipeline in run order. The comment on each line names the section that explains it. As written, each line runs a whole phase on one machine, and phase 3 then takes months. On a cluster, replace each line marked *split into jobs* with one job per dataset or per participant (section 5 lists the command each job runs). When those jobs are done, run the line itself once: it skips every participant already fitted and runs only the steps that work on a whole dataset or on all datasets together.

```bash
conda activate CBIG_DELSSOME_indiv                        # section 1

# List every dataset whose Euler ground truth you do not have (section 2.2). If you start
# from the cohort data only, that is all of them. Keep it exported for EVERY phase below,
# not only the euler step: phases 1, 2 and 3 all read it.
export DELSSOME_INDIV_RERUN_DS="<datasets>"               # "" if you have all of it

bash CBIG_DELSSOME_indiv_run.sh 05                        # quick: reports what already exists
bash CBIG_DELSSOME_indiv_run.sh euler                     # split into jobs; RERUN_DS only; before phase 1
bash CBIG_DELSSOME_indiv_run.sh 01                        # the predictor; phases 2 and 3 need it
bash CBIG_DELSSOME_indiv_run.sh 02                        # split into jobs, then run this line once: section 3.2
bash CBIG_DELSSOME_indiv_run.sh 03                        # split into jobs, then run this line once: section 3.3
bash CBIG_DELSSOME_indiv_run.sh 04
bash CBIG_DELSSOME_indiv_run.sh 05                        # writes outputs/export/ and outputs/report/
```

The scripts do not check the run order, so follow these rules:

* **`euler` must finish before phase 1**, because phase 1 trains on its output (section 2.2)
* **phase 1 must finish before phases 2 and 3**, because they read its checkpoint. **Phase 3's merge step must finish before phase 4**, because phase 4 reads `outputs/apply/gamlss_input.csv`
* **run a phase's line once more after its jobs are done**. A per-participant job skips the steps that cover a whole dataset, and a per-dataset job covers only its own dataset. The final run does the rest: phase 2's paired t-tests, including the test across the 12 training datasets (section 3.2), and phase 3's collect and merge steps (section 3.3)
* **re-submit a phase's jobs until every participant has a result**. Section 5 shows how to list the participants that still have no result

Every phase skips work already on disk, so re-submitting does not repeat finished work. Phase 5 reports on whatever exists and marks the rest as incomplete, so it is useful to run it both first and last.

---

## 1. Prerequisites

```bash
conda env create -f ../../indiv_level/environment.yml
conda activate CBIG_DELSSOME_indiv
```

Use this environment, not the group-level one, because phase 4 needs R with the `gamlss` package.

Phase 1 needs a GPU. Phases 2 and 3 use CPUs only, and they are the phases to split into many cluster jobs (section 5). Phase 4 runs in R on one CPU core, and phase 5 takes seconds.

---

## 2. Data layout

You provide two directories. They default to `./data` and `./cmaes`; set `DELSSOME_INDIV_DATA_DIR` and `DELSSOME_INDIV_CMAES_DIR` if your copies are somewhere else. A third, `./data_published_split`, is needed only if a dataset's split and its phase-3 cohort come from different data releases (section 2.1). Before it starts, every phase checks that its inputs exist, and stops with the path of anything missing.

```
$DELSSOME_INDIV_DATA_DIR/
├── <ds>/FC/DK68/<sub_id>_bld000.csv        68 x 68, headerless, no index
├── <ds>/FCD_cdf/DK68/<sub_id>_bld000.csv   1 x 10000, headerless
└── <ds>/demogr/demogr.csv                  subject_id, age_in_years, sex, site, scanner,
                                            TR, scan_length
```

The group SC, myelin and RSFC gradient used for every dataset are the HCP-YA maps in [`indiv_level/group_maps/DK68/`](../../indiv_level/group_maps/DK68/). You do not need to provide them.

`bld000` is the average across runs. You can instead provide several runs separately as `<sub_id>_bld001.csv` … `<sub_id>_bld006.csv`; the loader then averages the FC matrices after a Fisher z-transform, and averages the FCD CDFs directly. Use FC and FCD without site harmonisation. Site differences are handled later, inside the GAMLSS model (section 6).

**Build your FCD CDFs with the same window as the simulation**, or the FCD cost compares two different things. The window is `round(60 / TR)` frames long, with `TR` from your `demogr.csv`, and moves by one frame at a time. To check a finished file: its last element is the number of FCD pairs, so

```
n_windows = (1 + sqrt(1 + 8 * last_element)) / 2
should equal  round(scan_length / TR) - round(60 / TR) + 1
```

```
$DELSSOME_INDIV_CMAES_DIR/
├── <ds>/train_indiv_DELSSOME-pfic/{train,val,test}/sub_list.txt   40 / 20 / 20 (section 4)
├── <ds>/apply_indiv_DELSSOME-pfic/train/sub_list.txt              the full cohort
└── <ds>/indiv_Euler-pfic/                                         EULER GROUND TRUTH
    ├── train/trial1/seed1/<sub_id>/param_save_epoch{0..99}.pth
    └── test/trial1/seed_seed1_to_seed1/<sub_id>/best_from_test.pth
```

`train`, `val` and `test` mean two different things in this tree. Under `train_indiv_DELSSOME-pfic/` they are the predictor's participant split. Under `indiv_Euler-pfic/` they are the stages of one participant's CMA-ES fit: `train` is the 100-epoch search, and `val` and `test` rescore its best candidates. So `indiv_Euler-pfic/train/trial1/seed1/` holds the search of **every** participant in the split, including the predictor's validation and test participants, and phase 1 tells them apart using the three `sub_list.txt` files. Only the 20 test participants go through the `val` and `test` stages, because only they are compared in phase 2.

The suite writes its own results into the same tree, under `apply_indiv_DELSSOME-pfic/` and `all/train_indiv_DELSSOME-pfic/`. Euler fits are in `trial1` and DELSSOME fits in `trial2`, so neither overwrites the other.

**`indiv_Euler-pfic/` is the Euler CMA-ES ground truth**: for each participant, 100 CMA-ES epochs of 100 candidates, that is 10,000 `(parameter set, FC+FCD cost)` pairs, at a 5 ms integration step. Generating it took about 18,000 CPU hours for the 720 training and validation participants, plus about 7,000 for the Euler fits of the test participants. This is the most expensive step in the paper. The suite reads it where it exists, and generates it for the datasets named in `DELSSOME_INDIV_RERUN_DS` (section 2.2). The command for one participant is:

```bash
cd ../../indiv_level && export PYTHONPATH=$PWD
python -m scripts.CBIG_DELSSOME_indiv_cmaes \
    --ds-name ABCD --sub-id <sub_id> --engine euler \
    --mode all --num-epochs 100 --trial 1 --seed-idx 1
```

Allow about 40 MB of disk per participant, so about 29 GB for the 720 that train the predictor. `DELSSOME_TMP_DIR` needs about 24 GiB more for phase 1's sample cache. The cache is reused whenever the dataset list and split sizes match, so delete it after changing any input.

The searches of the training and validation participants are needed **only for the 12 training datasets**. LIFE and TCP are out-of-distribution datasets: the predictor is never trained or validated on them, so they need only the `test/` results of their 20 test participants, which phase 2 compares against.

The 14 datasets: **ABCD, GUSTO, devCCNP, PNC, HCP-D, HCP-YA, HCP-A, eNKI, SINGER, SG70, MACC, ADNI** train and validate the predictor. **LIFE** and **TCP** are not used for training or validation; the predictor is only applied to them. None of the cohorts can be redistributed; all are covered by their providers' Data Use Agreements.

### 2.1 An optional second data folder

`$DELSSOME_INDIV_SPLIT_DATA_DIR` (default `./data_published_split`) has the same layout as `$DELSSOME_INDIV_DATA_DIR`. When it exists, phases 1 and 2 read it; phase 3 always reads `$DELSSOME_INDIV_DATA_DIR`. It is for a dataset whose 40/20/20 split and Euler ground truth were computed on an earlier data release than the one used in phase 3. In the paper this is ADNI: its split was fitted on ADNI-2, and its phase-3 cohort comes from ADNI-3. If each of your datasets comes from one release, leave this folder out; phases 1 and 2 then print a `[note]` and read `$DELSSOME_INDIV_DATA_DIR`.

### 2.2 If you have no Euler ground truth

You can generate it with this suite:

```bash
export DELSSOME_INDIV_RERUN_DS="eNKI"                    # the datasets to generate
bash CBIG_DELSSOME_indiv_run.sh euler                    # or one job per participant: section 5
```

This covers the 40 + 20 + 20 participants in the dataset's `train`, `val` and `test` lists, and runs only the **search** stage: the 100 CMA-ES epochs whose saved results phase 1 trains on. Only the 20 test participants are rescored afterwards, and phase 2 does that. Re-run it until every participant is done; finished participants are skipped. **It must finish before phase 1 starts**, because phase 1 reads its output.

It takes about 25 CPU hours per participant: 2,000 for a training dataset (80 participants), 500 for LIFE or TCP (20 participants), and about 25,000 for all 14 datasets. For this reason it runs only for the datasets you name.

Naming a dataset in `DELSSOME_INDIV_RERUN_DS` changes three things. Together, they re-run that dataset from scratch:

| | with the dataset named | without |
| --- | --- | --- |
| phase 1's input check | checks that every participant in the split has a search on disk | assumes `indiv_Euler-pfic/` is complete |
| phase 2's Euler fits | recomputed, together with the DELSSOME fits | read from `indiv_Euler-pfic/` |
| phase 2 on a cluster (section 5) | one job per participant | one job per dataset |

Keep it set for the whole run, not only for the `euler` step, because phases 1, 2 and 3 all read it. Without it, phase 1 only checks that a dataset's `indiv_Euler-pfic/` exists, and would train on an incomplete one.

**Also name a dataset here if you correct its inputs**, even when you have its ground truth. Otherwise the Euler and DELSSOME fits use different data. We did this for eNKI: its FCD CDFs were rebuilt with the 43-frame window that its 1.4 s TR gives, and the whole dataset was re-run: ground truth, both fits in phase 2, and its phase-3 cohort.

---

## 3. The phases

```bash
bash CBIG_DELSSOME_indiv_run.sh 01     # train the cost predictor, and test it
bash CBIG_DELSSOME_indiv_run.sh 02     # Euler vs DELSSOME on the test participants
bash CBIG_DELSSOME_indiv_run.sh 03     # apply to all 12,005 participants, collect their E/I ratios
bash CBIG_DELSSOME_indiv_run.sh 04     # GAMLSS normative trajectory
bash CBIG_DELSSOME_indiv_run.sh 05     # export and report
bash CBIG_DELSSOME_indiv_run.sh all    # 01 -> 02 -> 03 -> 04 -> 05
```

Phases 2, 3 and 4 all depend on the predictor from phase 1. Phase 5 reports on whatever exists and marks the rest as incomplete, so it is useful to run it early.

### 3.1 Phase 1: the cost predictor

Trains the transformer cost predictor on the saved Euler search results of the 12 training datasets: 40 training and 20 validation participants each, so 4,800,000 training and 2,400,000 validation `(parameters, SC, FC, FCD-PDF) -> cost` samples. It then tests the predictor on the 20 test participants of each dataset.

**By default this trains once, with the hyper-parameters chosen in the paper**, stored in [`config/published_hparams.json`](config/published_hparams.json): transformer hidden dimension 128, 16 attention heads, 5 layers, initial learning rate 2.2e-4 with gamma = 0.97, and 2-layer MLPs of 146 and 58 units. They were chosen by a search of 50 Optuna trials. To re-run that search (about 65 h on one RTX 3090; it will likely choose different hyper-parameters):

```bash
DELSSOME_INDIV_N_TRIALS=50 bash CBIG_DELSSOME_indiv_run.sh 01
```

* **Outputs**: `outputs/predictor/pFIC_DK68_predictor.ckpt` (a copy of the best checkpoint; phases 2 and 3 read it from here), and `test_pred.csv` under the run's test directory
* **Check**: correlation between the predicted cost and the cost from Euler integration, for each dataset and cost term. It fails only when the predicted cost does not follow the true cost at all. In that case the results of phases 2 and 3 would mean nothing
* **Cost**: 1-2 h on one RTX 3090 for the single fit; about 65 h for the 50-trial search

### 3.2 Phase 2: Euler vs DELSSOME (Fig. 4)

For the 20 test participants of each dataset, DELSSOME CMA-ES runs **one** search of 100 epochs, which produces 10,000 candidate parameter sets. The best 100 are rescored by Euler integration at dt = 5 ms, and the single best at dt = 0.5 ms. Both methods use Euler integration for these validation and test steps, so their results can be compared directly.

The Euler fits are read from `indiv_Euler-pfic/`. They are recomputed instead, at about 25 CPU hours per participant, for any dataset named in `DELSSOME_INDIV_RERUN_DS` (section 2.2), or for all 14 datasets with `DELSSOME_INDIV_RUN_EULER_ARM=1`. If the search already exists, only the validation and test rescoring is redone, which takes minutes.

Both methods skip a participant whose result is already on disk; delete the result to fit that participant again (section 5.1). If you name a single participant, the paired t-test at the end is skipped. If you name only a dataset, the t-test covers that dataset alone. The test across the 12 training datasets runs only when you run the phase with no arguments, so do that once after all jobs are done.

**The paper's claim is that DELSSOME reaches a cost no worse than Euler.** Across the 12 training datasets the paired t-test gives *P* = 0.892 (df = 11, one pair per dataset). The two out-of-distribution datasets are each tested on their own 20 participants: *P* = 0.196 (LIFE) and *P* = 0.567 (TCP), df = 19 each. The check fails when DELSSOME is significantly **worse**, and prints a warning when it is significantly better. Either result means something has changed, but only the first contradicts the paper.

### 3.3 Phase 3: E/I ratio for all 12,005 participants

Runs the same DELSSOME fit for every participant in `apply_indiv_DELSSOME-pfic/train/sub_list.txt`, across all 14 datasets. It reads `$DELSSOME_INDIV_DATA_DIR`, never the second data folder of section 2.1. A participant's regional E/I ratio is the time average of S_E / S_I under the best parameter set. The normative model is fitted to the mean of these ratios across the 68 cortical regions.

Then `indiv_level/scripts/CBIG_DELSSOME_indiv_collect_EI.py` gathers the results of the participants in `sub_list.txt` into one table per dataset, and `scripts/CBIG_DELSSOME_indiv_merge_ei.py` joins those tables into `outputs/apply/gamlss_input.csv`. Neither step runs inside a per-participant job: naming a participant skips the collect step, and naming a participant or a dataset skips the merge step. After the jobs are done, run the script once with no arguments. Every participant prints `[skip]`, and only the tables are rebuilt. The merge step adds the dataset name to the front of `site_scanner`, so two datasets that both call a scanner "Prisma" stay separate sites in the GAMLSS model.

* **Cost**: about 6,000 CPU hours, compared with about 300,000 for the same fits with Euler alone. Run it as one job per participant (section 5)
* **Resumable**: a participant whose `best_from_test.pth` already exists is skipped

**Participant count.** Phase 3 fits everyone in `apply_indiv_DELSSOME-pfic/train/sub_list.txt`, so apply the exclusions from the paper's Methods when you build those lists: SINGER 39 (neurological or psychiatric disorders, brain tumour), HCP-A 13 (age capped at 100 years in the data), GUSTO 4 and ABCD 3 (quality control) and TCP 1 (non-binary gender). ABCD contributes one scan per participant: the year-2 scan when both visits exist. The paper's cohort is 12,005 after these exclusions, and phase 4 fits whatever phase 3 collected.

### 3.4 Phase 4: the normative trajectory (Figs. 5-6)

```bash
bash CBIG_DELSSOME_indiv_04_gamlss.sh fit      # the published model
bash CBIG_DELSSOME_indiv_04_gamlss.sh rois     # the same, per cortical region (Fig. 6)
bash CBIG_DELSSOME_indiv_04_gamlss.sh search   # the comparison of distribution families
bash CBIG_DELSSOME_indiv_04_gamlss.sh all
```

The published model is SHASHo2 with a cubic B-spline age effect (4 degrees of freedom on mu and 3 on sigma), sex as a fixed effect, scanner site as a random effect, and nu and tau constant. It is included in the release as [`../../indiv_level/GAMLSS/configs/SHASHo2_bs_df4.json`](../../indiv_level/GAMLSS/configs/SHASHo2_bs_df4.json). This phase only provides the cohort table and the list of distribution families to compare.

`search` fits the model with each of the 47 distribution families in [`config/gamlss/dist_search.txt`](config/gamlss/dist_search.txt) and ranks them by BIC. In the paper, **SHASHo2 beat SHASHo by 0.12 BIC** across 12,005 participants, so the check asks whether SHASHo2 is within 10 BIC of the best family, not whether it ranks first.

If `Rscript` is not on the path, this phase prints `[skip]` and exits with code 0.

### 3.5 Phase 5: export and report

Exports the run as six CSV tables under `outputs/export/`, about half a megabyte in total (a full run writes hundreds of gigabytes), and writes a summary of which results were reproduced to `outputs/report/summary.txt`. The pass/fail checks run at the end of phases 1, 2 and 4 (section 3.6).

| Table | One row per |
| --- | --- |
| `predictor.csv` | training dataset × cost term: test-split MSE and correlation between predicted and Euler cost |
| `benchmark.csv` | dataset × method (Euler or DELSSOME): mean and standard deviation of each cost term and of `total_cost` over the 20 test participants |
| `benchmark_stats.csv` | dataset, plus one row pooling the 12 training datasets: the paired t-test behind Fig. 4 |
| `ei_summary.csv` | dataset: participant count, age range and mean, mean and standard deviation of cortical E/I ratio |
| `gamlss_dist_comparison.csv` | distribution family that produced a fit: AIC, BIC, deviance and convergence, ranked by BIC |
| `gamlss_centiles.csv` | age × sex: the fitted SHASHo2 parameters, the 2.5–97.5 centiles of mean cortical E/I ratio, and the growth rate of the median (Figs. 5a-b) |

No table has a participant ID or a row per participant.

The published values are in the paper's Source Data: per-participant total cost for Fig. 4 in sheet `Fig4`, the normative curves in `Fig5_trajectories`, and the network and regional trajectories in the `Fig6*` sheets.

### 3.6 Running the checks directly

Each check is a separate script that takes its input files as arguments:

```bash
python scripts/CBIG_DELSSOME_indiv_check_predictor.py --test-pred <test_pred.csv> \
    --out outputs/export/predictor.csv
python scripts/CBIG_DELSSOME_indiv_check_benchmark.py --cmaes-dir cmaes \
    --datasets <all 14> --train-datasets <the 12> --out-dir outputs/export
python scripts/CBIG_DELSSOME_indiv_check_gamlss.py --gamlss-dir outputs/gamlss \
    --out-dir outputs/export
```

To compare two of your own runs, pass the earlier run's export as `--reference` to the predictor check (its `predictor.csv`) or the GAMLSS check (its export folder). The difference is printed as a note and never fails the check.

---

## 4. Participant splits, and what "replication" means here

**The splits are not included.** They are lists of participant IDs, and both the cohorts and their IDs are covered by Data Use Agreements. What is included is the method: 40 training, 20 validation and 20 test participants drawn at random from each dataset.

```bash
python scripts/CBIG_DELSSOME_indiv_draw_splits.py \
    --ds-name ABCD --candidates my_abcd_subjects.txt --cmaes-dir cmaes --seed 1
```

For HCP-YA the paper drew only from participants **not** used to train the group-level model; pass that list with `--exclude` to do the same. LIFE and TCP are used only for testing, so draw them with `--n-train 0 --n-val 0`.

Your test participants will therefore differ from ours, and so will your per-dataset means. Each fit also draws its own random seeds, and floating-point results differ across machines. What should reproduce is the conclusion: that Euler and DELSSOME costs do not differ significantly, and that the lifespan trajectory has the shape reported in the paper. The check scripts test these two points.

---

## 5. Cost, and running on a cluster

On a cluster, submit one job for each unit of work in the table below, using your cluster's job scheduler. Each job runs one command:

| Phase | Jobs | Each job runs | Time | Request per job |
| --- | --- | --- | --- | --- |
| *euler* (section 2.2), only if you need it | 1 per participant of each `DELSSOME_INDIV_RERUN_DS` dataset (80 for a training dataset, 20 for LIFE or TCP) | `CBIG_DELSSOME_indiv_euler_ground_truth.sh <ds> <sub_id>` | about 25 CPU hours each | 1 CPU core, 4 GB, 48 h |
| 1 predictor | 1 | `CBIG_DELSSOME_indiv_01_train_predictor.sh` | 1-2 h with fixed hyper-parameters, about 65 h for the Optuna search | 1 GPU, 64 GB, 120 h |
| 2 benchmark | 14, one per dataset | `CBIG_DELSSOME_indiv_02_benchmark.sh <ds>` | 20 participants each, one after another within the job | 1 CPU core, 8 GB, 96 h |
| 2 benchmark, a `DELSSOME_INDIV_RERUN_DS` dataset | 20, one per test participant | `CBIG_DELSSOME_indiv_02_benchmark.sh <ds> <sub_id>` | minutes if *euler* has run, otherwise about 25 CPU hours each | 1 CPU core, 8 GB, 48 h |
| 3 apply | 12,005, one per participant | `CBIG_DELSSOME_indiv_03_apply.sh <ds> <sub_id>` | about 6,000 CPU hours in total | 1 CPU core, 4 GB, 24 h |
| 4 GAMLSS | 1 | `CBIG_DELSSOME_indiv_04_gamlss.sh all` | 47 family fits for the BIC comparison, then 1 fit + 68 regional fits | 1 CPU core, 32 GB, 96 h |
| 5 report | — | `CBIG_DELSSOME_indiv_run.sh 05`, no job needed | seconds | — |

`<ds>` is one of the 14 datasets. The participants come from the lists under `cmaes/<ds>/`: *euler* covers all three of `train_indiv_DELSSOME-pfic/{train,val,test}/`, phase 2 the `test/` list, and phase 3 `apply_indiv_DELSSOME-pfic/train/sub_list.txt`. In phase 2, a dataset named in `DELSSOME_INDIV_RERUN_DS` gets one job per participant, because its Euler fits are recomputed there, and 20 of them in one job would exceed a typical job time limit.

When a phase's jobs are done, run its line in section 0 once: `CBIG_DELSSOME_indiv_run.sh 02` or `03`. Every participant prints `[skip]`, and only the steps that need all of the phase's jobs are run: phase 2's paired t-tests on all 14 datasets, including the test across the 12 training datasets, and phase 3's collect and merge steps.

Every job skips a participant whose result is already on disk, so re-submitting is safe. To submit only what is left, list the participants that still have no result. For phase 3:

```bash
# Prints one command for each phase-3 participant that has no result yet. The parentheses
# keep the setup script's variables and functions out of your shell.
( source CBIG_DELSSOME_indiv_00_setup_env.sh
  for ds in $(delssome_indiv_all_ds); do
      while read -r sub; do
          [ -n "${sub}" ] || continue
          [ -f "$(delssome_indiv_best_from_test "${ds}" delssome "${sub}")" ] ||
              echo "bash ${DELSSOME_INDIV_DIR}/CBIG_DELSSOME_indiv_03_apply.sh ${ds} ${sub}"
      done < "${DELSSOME_INDIV_CMAES_DIR}/${ds}/apply_indiv_DELSSOME-pfic/train/sub_list.txt"
  done )
```

Most job schedulers limit how many jobs one user can have in the queue, and phase 3 has 12,005 participants. Submit it in batches of about 1,000: submit a batch, wait for it to finish, list the participants still without a result, and submit the next batch.

The full pipeline for the paper took about 185 hours (about 8 days) on 200 CPUs and one GPU, not counting the Euler ground truth.

### 5.1 Clearing outputs before a re-run

`outputs/` and the files the suite writes under `cmaes/` are safe to delete. Keep the `sub_list.txt` files, which are the participant lists you provide. Keep the `indiv_Euler-pfic/` folders too: regenerating them costs thousands of CPU hours.

```bash
rm -rf outputs
rm -rf cmaes/*/apply_indiv_DELSSOME-pfic/*/trial* cmaes/all   # keeps sub_list.txt and the Euler ground truth
```

---

## 6. Out of scope

* **The group-level results.** See [../group_level/](../group_level/).
* **ComBat/ComBatLS harmonisation.** The paper handles site differences inside the GAMLSS model, through the `site_scanner` random effect, instead of harmonising the inputs beforehand.
* **The figures themselves.** This suite produces the tables behind Figs. 4-6, not the figures.
