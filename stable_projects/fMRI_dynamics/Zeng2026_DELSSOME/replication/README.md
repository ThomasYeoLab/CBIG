# Replication

Reproducing the paper's results requires the cohorts it was built on — HCP-YA and PNC for the group-level analyses, and fourteen datasets for the individual-level ones. All are governed by their providers' Data Use Agreements and none is redistributed here. Bring your own copy of the data and the scripts in this folder will re-run the paper's analyses.

Expect the conclusions to reproduce, not the exact numbers. Datasets add and withdraw participants over time, so your participant lists will differ from the paper's, and results also vary slightly across machines. The check scripts in each suite test the paper's conclusions. The published values behind every figure are in the paper's Source Data.

- [`group_level/`](group_level/) — the group-level replication suite: the three DELSSOME cost predictors, the Euler-vs-DELSSOME CMA-ES benchmark, and the PNC age-group application, in four phases. **Start at [`group_level/README.md`](group_level/README.md).**
- [`indiv_level/`](indiv_level/) — the individual-level replication suite: the cost predictor trained across 12 datasets, the Euler-vs-DELSSOME comparison on each dataset's 20 held-out participants and two out-of-distribution cohorts, the E/I ratio of all participants, and the GAMLSS normative lifespan trajectory, in five phases. **Start at [`indiv_level/README.md`](indiv_level/README.md).**
- `config/CBIG_DELSSOME_python_env.yml` — conda environment for the group-level pipeline. The individual-level suite uses [../indiv_level/environment.yml](../indiv_level/environment.yml) instead, which adds R and `gamlss`.
- `config/CBIG_DELSSOME_tested_config.sh` — the environment this project was last tested with
- `config/CBIG_DELSSOME_generate_standalone.sh` — build a stand-alone copy of the project

Nothing here is needed to *use* DELSSOME:

- per-participant E/I ratios → [../indiv_level/README.md](../indiv_level/README.md)
- group-level model inversion → [../group_level/README.md](../group_level/README.md)
- runnable demos on bundled data → [../examples/](../examples/)
