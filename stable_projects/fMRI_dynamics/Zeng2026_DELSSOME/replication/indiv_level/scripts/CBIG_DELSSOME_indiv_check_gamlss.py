# Written by Tianchu Zeng, Fang Tian and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Phase 4 verdict: model selection and the normative trajectory (Figs. 5-6).

Two things are checked, and only one of them is strict.

*Model selection.* SHASHo2 was adopted for all final analyses, but it beat SHASHo by only
0.12 BIC over 12,005 participants. So the check is that SHASHo2 is within ``BIC_MARGIN``
of the best family, not that it ranks first.

*Centiles.* Exported, and optionally compared with an earlier run's export
(``--reference``). A difference is reported, never failed: a different cohort composition
moves the curves legitimately.

Example::

    python scripts/CBIG_DELSSOME_indiv_check_gamlss.py \\
        --gamlss-dir outputs/gamlss --config-stem SHASHo2_bs_df4 --out-dir outputs/export

Exits non-zero if the adopted distribution is not competitive on BIC.
"""

import argparse
import os
import sys

import numpy as np
import pandas as pd

from CBIG_DELSSOME_indiv_tables import gamlss_dist_table, gamlss_centile_table

#: The distribution the paper adopted.
ADOPTED = "SHASHo2"
#: Allowed BIC gap to the best family. The top two were 0.12 apart in the paper.
BIC_MARGIN = 10.0
#: Published BIC of the winning fit, for reporting only.
PUBLISHED_BIC = 15687.226


def check_distributions(dist, out_dir):
    """Strict half: is the adopted distribution competitive on BIC?"""
    if dist is None:
        print("[note] no distribution_comparison.csv; phase 4's `search` step was not run. "
              "Model selection not checked.")
        return 0
    dist.to_csv(os.path.join(out_dir, "gamlss_dist_comparison.csv"), index=False)
    print(f"Wrote gamlss_dist_comparison.csv ({len(dist)} families)\n")
    print(dist.head(5).to_string(index=False))
    print()

    if ADOPTED not in set(dist.distribution):
        raise Exception(
            f"Failed. {ADOPTED} is not in the distribution comparison, so the paper's "
            f"model was never fitted. Check config/gamlss/dist_search.txt.")
    row = dist[dist.distribution == ADOPTED].iloc[0]
    best = dist.iloc[0]
    gap = row.bic - best.bic
    print(f"{ADOPTED}: BIC {row.bic:.3f}, rank {int(row.bic_rank)} of {len(dist)} "
          f"({gap:+.3f} vs the best, {best.distribution}); published {PUBLISHED_BIC:.3f}")
    if gap > BIC_MARGIN:
        raise Exception(
            f"Failed. {ADOPTED} is {gap:.1f} BIC behind {best.distribution}, more than the "
            f"{BIC_MARGIN} margin. The paper adopted {ADOPTED} for all final analyses, so "
            f"a gap this size means the model selection did not reproduce.")
    print(f"Passed! {ADOPTED} is competitive on BIC (within {BIC_MARGIN} of the best).")
    return 0


def check_centiles(centiles, reference_dir, out_dir):
    """Reported half: how far the normative curves moved. Never fails."""
    if centiles is None:
        print("[note] no population centile files; phase 4's `fit` step was not run.")
        return
    centiles.to_csv(os.path.join(out_dir, "gamlss_centiles.csv"), index=False)
    print(f"\nWrote gamlss_centiles.csv ({len(centiles)} rows, "
          f"{centiles.sex.nunique()} sexes)")

    if not reference_dir:
        return
    ref_path = os.path.join(reference_dir, "gamlss_centiles.csv")
    if not os.path.isfile(ref_path):
        print(f"[note] no reference at {ref_path}; skipping the centile comparison.")
        return
    ref = pd.read_csv(ref_path)
    shared = [c for c in centiles.columns
              if c in ref.columns and np.issubdtype(centiles[c].dtype, np.number)]
    if not shared or len(ref) != len(centiles):
        print(f"[warn] centile tables are not comparable "
              f"(ours {centiles.shape}, reference {ref.shape}); skipping.")
        return
    diffs = {c: float(np.nanmax(np.abs(centiles[c].to_numpy() - ref[c].to_numpy())))
             for c in shared}
    worst = max(diffs, key=diffs.get)
    print(f"[note] largest absolute centile difference vs the reference: "
          f"{diffs[worst]:.5g} (column '{worst}')")


def check(args):
    os.makedirs(args.out_dir, exist_ok=True)
    dist = gamlss_dist_table(args.gamlss_dir)
    centiles = gamlss_centile_table(args.gamlss_dir, args.config_stem)
    if dist is None and centiles is None:
        raise SystemExit(
            f"[error] nothing to check under {args.gamlss_dir}. Run phase 4 first.")
    state = check_distributions(dist, args.out_dir)
    check_centiles(centiles, args.reference, args.out_dir)
    return state


def build_parser():
    p = argparse.ArgumentParser(
        description="Check GAMLSS model selection and the normative trajectory.")
    p.add_argument("--gamlss-dir", required=True, help="outputs/gamlss.")
    p.add_argument("--config-stem", default="SHASHo2_bs_df4")
    p.add_argument("--reference", default="",
                   help="Optional: an earlier run's export directory, to compare centiles with.")
    p.add_argument("--out-dir", required=True)
    return p


def main():
    sys.exit(check(build_parser().parse_args()))


if __name__ == "__main__":
    main()
