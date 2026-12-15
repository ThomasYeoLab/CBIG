# Written by Tianchu Zeng, Fang Tian and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Concatenate the per-dataset E/I tables from phase 3 into the one table GAMLSS fits.

``CBIG_DELSSOME_indiv_collect_EI.py`` (in ``indiv_level/scripts/``) writes one table per dataset. The
normative model is fitted across all of them at once, so they have to become one table --
with a ``dataset`` column added, and ``site_scanner`` made globally unique so the GAMLSS
random effect separates sites that happen to share a label across cohorts.

Example::

    python scripts/CBIG_DELSSOME_indiv_merge_ei.py \\
        --in-dir outputs/apply --datasets ABCD PNC ... \\
        --out outputs/apply/gamlss_input.csv \\
        --summary outputs/export/ei_summary.csv

Exits non-zero if no per-dataset table was found.
"""

import argparse
import os
import sys

import pandas as pd

#: Columns GAMLSS/CBIG_fit_gamlss_model.R requires of its input table.
REQUIRED = ("age_in_years", "numeric_sex", "site_scanner", "ei_ratio_mean")


def merge(args):
    frames, missing = [], []
    for ds in args.datasets:
        path = os.path.join(args.in_dir, f"{ds}_gamlss_input.csv")
        if not os.path.isfile(path):
            missing.append(ds)
            continue
        df = pd.read_csv(path)
        absent = [c for c in REQUIRED if c not in df.columns]
        if absent:
            raise SystemExit(
                f"[error] {path} is missing {absent}. It should be the output of "
                f"CBIG_DELSSOME_indiv_collect_EI.py --from-pth with --demogr supplied; "
                f"without demographics it cannot carry age or site.")
        df.insert(0, "dataset", ds)
        # Two cohorts can both call a scanner "Prisma". Left as-is, the GAMLSS random
        # effect would pool them into one site and absorb a real between-cohort difference.
        df["site_scanner"] = ds + "_" + df["site_scanner"].astype(str)
        frames.append(df)

    if missing:
        print(f"[warn] no table for {len(missing)} dataset(s): {', '.join(missing)}")
    if not frames:
        raise SystemExit(
            f"[error] no per-dataset tables under {args.in_dir}. Run phase 3 first.")

    merged = pd.concat(frames, ignore_index=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    merged.to_csv(args.out, index=False)
    print(f"Wrote {args.out}: {len(merged)} participants across "
          f"{merged.dataset.nunique()} datasets, {merged.site_scanner.nunique()} sites")

    n_missing_ei = int(merged.ei_ratio_mean.isna().sum())
    if n_missing_ei:
        print(f"[warn] {n_missing_ei} participant(s) have no E/I ratio; GAMLSS will drop them.")

    if args.summary:
        # Imported here so torch is needed only with --summary.
        from CBIG_DELSSOME_indiv_tables import ei_summary_table
        os.makedirs(os.path.dirname(os.path.abspath(args.summary)), exist_ok=True)
        summary = ei_summary_table(args.out)
        summary.to_csv(args.summary, index=False)
        print(f"Wrote {args.summary}\n")
        print(summary.to_string(index=False, float_format=lambda v: f"{v:.4g}"))
    return 0


def build_parser():
    p = argparse.ArgumentParser(
        description="Merge per-dataset E/I tables into the GAMLSS input table.")
    p.add_argument("--in-dir", required=True, help="Directory of <ds>_gamlss_input.csv.")
    p.add_argument("--datasets", nargs="+", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--summary", default="",
                   help="Also write the de-identified per-dataset summary here.")
    return p


def main():
    sys.exit(merge(build_parser().parse_args()))


if __name__ == "__main__":
    main()
