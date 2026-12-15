# Written by Tianchu Zeng, Fang Tian and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Turn this suite's raw outputs into the six exported tables (README.md section 3.5).

Imported by both the exporter and the three check scripts, so a table and its check are
always computed the same way.

Every cohort is under a Data Use Agreement, so nothing here writes a participant
identifier or a per-participant row; every table is an aggregate.
"""

import os
import glob

import numpy as np
import pandas as pd
from scipy import stats
import torch

#: The three cost terms DELSSOME predicts, in the order the predictor emits them.
COST_TERMS = ("corr_loss", "l1_loss", "ks_loss")
#: Their sum -- the FC+FCD cost the paper reports, (1 - r) + d + KS.
TOTAL = "total_cost"


# --------------------------------------------------------------------------- #
# Phase 1 -- predictor accuracy
# --------------------------------------------------------------------------- #
def predictor_table(test_pred_csv):
    """Per-dataset accuracy of the cost predictor, from the tester's dump.

    ``CBIG_DELSSOME_indiv_predictor_tester.py`` writes ``test_pred.csv`` with one row per
    evaluated (participant, candidate parameter set): the Euler-integrated cost terms and
    the predictor's estimate of each.

    Args:
        test_pred_csv (str): path to that file.

    Returns:
        DataFrame: one row per (dataset, cost term), with the mean and standard deviation
        of the squared error and the correlation between predicted and Euler-integrated
        cost -- the two quantities the paper's predictor is judged on.
    """
    df = pd.read_csv(test_pred_csv)

    rows = []
    for ds, g in df.groupby("ds_name", sort=True):
        for term in COST_TERMS:
            truth, pred = g[term].to_numpy(), g[f"pred_{term}"].to_numpy()
            sq_err = (pred - truth) ** 2
            # A constant column would make Pearson's r undefined; report NaN rather than
            # letting numpy warn and hand back a silent nan.
            corr = (np.corrcoef(pred, truth)[0, 1]
                    if truth.std() > 0 and pred.std() > 0 else np.nan)
            rows.append({
                "dataset": ds,
                "cost_term": term,
                "n_sample": len(g),
                "mse_mean": sq_err.mean(),
                "mse_std": sq_err.std(ddof=1) if len(g) > 1 else np.nan,
                "corr_pred_ground": corr,
            })
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# Phase 2 -- Euler vs DELSSOME
# --------------------------------------------------------------------------- #
def _read_cost(path):
    """The four test-stage cost terms from one ``best_from_test.pth``, or ``None``."""
    saved = torch.load(path, map_location="cpu", weights_only=False)
    if "total_loss" not in saved:
        return None
    out = {}
    for term in COST_TERMS:
        out[term] = float(np.asarray(saved[term]).ravel()[0])
    out[TOTAL] = float(np.asarray(saved["total_loss"]).ravel()[0])
    return out


def _arm_dir(cmaes_dir, ds, arm, n_seed):
    """Where one arm's test-stage results for a dataset live.

    The folder is named after the candidate pool the stage scored, which is one search
    (``seed_seed1_to_seed1``) in the published protocol.
    """
    target, trial = (("indiv_Euler-pfic", 1) if arm == "Euler"
                     else ("apply_indiv_DELSSOME-pfic", 2))
    return os.path.join(cmaes_dir, ds, target, "test", f"trial{trial}",
                        f"seed_seed1_to_seed{n_seed}")


def collect_costs(cmaes_dir, datasets, n_seed=1):
    """Per-participant test costs for both arms, for each dataset's test participants.

    Only the participants in ``<ds>/train_indiv_DELSSOME-pfic/test/sub_list.txt`` are
    read. The arm folders hold more than that: phase 3 writes every cohort participant's
    result into the DELSSOME arm's folder, and an Euler tree may hold another draw's test
    participants.

    Returns:
        DataFrame: columns ``dataset``, ``arm``, ``subject``, the three cost terms and
        ``total_cost``. ``subject`` is kept only so the two arms can be paired; it is
        dropped before anything is written to disk.
    """
    rows = []
    for ds in datasets:
        test_list = os.path.join(cmaes_dir, ds, "train_indiv_DELSSOME-pfic", "test",
                                 "sub_list.txt")
        if not os.path.isfile(test_list):
            print(f"[warn] {ds}: no test list at {test_list}; skipping it")
            continue
        with open(test_list) as fh:
            test_subs = {s.strip() for s in fh if s.strip()}
        for arm in ("Euler", "DELSSOME"):
            root = _arm_dir(cmaes_dir, ds, arm, n_seed)
            for path in sorted(glob.glob(os.path.join(root, "*", "best_from_test.pth"))):
                if os.path.basename(os.path.dirname(path)) not in test_subs:
                    continue
                cost = _read_cost(path)
                if cost is None:
                    print(f"[warn] {path} has no total_loss; skipping it")
                    continue
                rows.append(dict(dataset=ds, arm=arm,
                                 subject=os.path.basename(os.path.dirname(path)), **cost))
    return pd.DataFrame(rows)


def benchmark_tables(costs, train_datasets=None):
    """Summarise the Euler-vs-DELSSOME comparison, and test the paper's claim.

    The claim (Fig. 4) is a negative one: DELSSOME CMA-ES reaches a cost no worse than
    Euler CMA-ES. The paper tests it at two levels, and they are not the same test:

    * Fig. 4a pools the **12 training datasets** and pairs their means, df = 11.
    * Figs. 4b and 4c test each out-of-distribution dataset on its own 20 paired
      participants, df = 19.

    So the across-dataset row is computed over ``train_datasets`` alone.

    Args:
        costs (DataFrame): as returned by :func:`collect_costs`.
        train_datasets (list): the 12 datasets the predictor was trained on. When None,
            every dataset present is pooled and the row is labelled accordingly.

    Returns:
        tuple: ``(benchmark, stats)`` DataFrames. Neither carries a participant ID.
    """
    if costs.empty:
        return pd.DataFrame(), pd.DataFrame()

    summary = (costs.groupby(["dataset", "arm"])
               .agg(n=(TOTAL, "size"),
                    **{f"{c}_{s}": (c, s)
                       for c in list(COST_TERMS) + [TOTAL]
                       for s in ("mean", "std")})
               .reset_index()
               .sort_values(["dataset", "arm"]))

    rows, per_ds_means = [], []
    for ds, g in costs.groupby("dataset", sort=True):
        wide = g.pivot_table(index="subject", columns="arm", values=TOTAL)
        # Only participants fitted by BOTH arms can be paired. An unpaired one is a
        # half-finished run, not a result, so say how many were dropped.
        paired = wide.dropna()
        if {"Euler", "DELSSOME"} - set(paired.columns) or len(paired) < 2:
            print(f"[warn] {ds}: {len(paired)} paired participant(s); skipping its t-test")
            continue
        if len(paired) < len(wide):
            print(f"[warn] {ds}: {len(wide) - len(paired)} participant(s) missing an arm, "
                  f"excluded from the pairing")
        t, p = stats.ttest_rel(paired["DELSSOME"], paired["Euler"])
        rows.append({"scope": ds, "n_pair": len(paired), "df": len(paired) - 1,
                     "mean_euler": paired["Euler"].mean(),
                     "mean_delssome": paired["DELSSOME"].mean(),
                     "mean_difference": (paired["DELSSOME"] - paired["Euler"]).mean(),
                     "t": t, "p_value": p})
        per_ds_means.append((ds, paired["Euler"].mean(), paired["DELSSOME"].mean()))

    # Across datasets: one pair per dataset, the df = 11 test over the 12 training datasets.
    # Out-of-distribution datasets are tested on their own rows above (Figs. 4b-c).
    means = pd.DataFrame(per_ds_means, columns=["dataset", "Euler", "DELSSOME"])
    if train_datasets is not None:
        pooled = [d for d in train_datasets if d in set(means.dataset)]
        dropped = sorted(set(means.dataset) - set(pooled))
        means = means[means.dataset.isin(pooled)]
        if dropped:
            print(f"[note] excluded from the across-dataset test (out of distribution, "
                  f"reported individually): {', '.join(dropped)}")
    if len(means) >= 2:
        t, p = stats.ttest_rel(means["DELSSOME"], means["Euler"])
        rows.append({"scope": f"across {len(means)} datasets", "n_pair": len(means),
                     "df": len(means) - 1,
                     "mean_euler": means["Euler"].mean(),
                     "mean_delssome": means["DELSSOME"].mean(),
                     "mean_difference": (means["DELSSOME"] - means["Euler"]).mean(),
                     "t": t, "p_value": p})
    return summary, pd.DataFrame(rows)


# --------------------------------------------------------------------------- #
# Phase 3 -- the cohort
# --------------------------------------------------------------------------- #
def ei_summary_table(gamlss_input_csv):
    """Per-dataset E/I ratio and age summary of the collected cohort.

    Deliberately an aggregate: the 12,005-row table this is built from is the GAMLSS
    input, and it is not redistributable.
    """
    df = pd.read_csv(gamlss_input_csv)
    if "dataset" not in df.columns:
        raise SystemExit(
            f"[error] {gamlss_input_csv} has no 'dataset' column. It should be the table "
            f"CBIG_DELSSOME_indiv_merge_ei.py writes, not a per-dataset one.")
    out = (df.groupby("dataset", sort=True)
           .agg(n=("ei_ratio_mean", "size"),
                age_min=("age_in_years", "min"),
                age_max=("age_in_years", "max"),
                age_mean=("age_in_years", "mean"),
                ei_ratio_mean=("ei_ratio_mean", "mean"),
                ei_ratio_std=("ei_ratio_mean", "std"))
           .reset_index())
    return out


# --------------------------------------------------------------------------- #
# Phase 4 -- GAMLSS
# --------------------------------------------------------------------------- #
def gamlss_dist_table(gamlss_dir):
    """The BIC ranking written by ``CBIG_compare_gamlss_dists.R``, or ``None``."""
    path = os.path.join(gamlss_dir, "dist_search", "distribution_comparison.csv")
    if not os.path.isfile(path):
        return None
    df = pd.read_csv(path)
    df.columns = [c.strip().lower() for c in df.columns]
    df = df.sort_values("bic").reset_index(drop=True)
    df.insert(0, "bic_rank", df.index + 1)
    return df


def gamlss_centile_table(gamlss_dir, config_stem):
    """Male and female population centiles of mean cortical E/I ratio, stacked long.

    These are the Fig. 5a curves: a normative trajectory, not participant data.
    """
    frames = []
    for sex in ("male", "female"):
        path = os.path.join(gamlss_dir, config_stem, f"{sex}_population_centiles.csv")
        if not os.path.isfile(path):
            continue
        df = pd.read_csv(path)
        # Add a sex column only if the file lacks one.
        if "sex" not in df.columns:
            df.insert(0, "sex", sex)
        elif not (df["sex"].astype(str) == sex).all():
            print(f"[warn] {path} is labelled {sorted(set(df['sex']))}, not '{sex}'; "
                  f"keeping the file's own labels")
        frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else None
