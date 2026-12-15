# Written by Tianchu Zeng, Fang Tian and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Phase 5 report: what reproduced, what did not, and what has not been run yet.

Reads ``outputs/export/`` and prints a summary of the three published claims this suite
can test. Deliberately never fails: the verdicts belong to the
check scripts, which each phase runs. This is the "where do I stand" view, and it is most
useful when half the phases are still going.

Example::

    python scripts/CBIG_DELSSOME_indiv_analysis.py \\
        --export-dir outputs/export --out outputs/report/summary.txt
"""

import argparse
import os
import sys

import pandas as pd

#: What the paper reports, so the report can put both numbers on one line.
PUBLISHED = {
    "across 12 datasets": 0.892,
    "LIFE": 0.196,
    "TCP": 0.567,
}
#: Participants in the published cohort, which is what the phase-3 lists hold. See
#: README.md section 3.3.
PUBLISHED_N = 12005
ADOPTED = "SHASHo2"


def _load(export_dir, name):
    path = os.path.join(export_dir, name)
    return pd.read_csv(path) if os.path.isfile(path) else None


def section(out, title):
    out.append("")
    out.append(title)
    out.append("-" * len(title))


def report(args):
    out = []
    out.append("DELSSOME individual-level replication -- summary")
    out.append("=" * 47)
    out.append(f"export: {os.path.abspath(args.export_dir)}")

    # -- phase 1 ------------------------------------------------------------------
    section(out, "Phase 1 -- cost predictor")
    pred = _load(args.export_dir, "predictor.csv")
    if pred is None:
        out.append("  not run (no predictor.csv)")
    else:
        out.append(f"  {pred.dataset.nunique()} datasets x {pred.cost_term.nunique()} cost terms")
        out.append(f"  predicted-vs-ground correlation: "
                   f"min {pred.corr_pred_ground.min():.3f}, "
                   f"median {pred.corr_pred_ground.median():.3f}, "
                   f"max {pred.corr_pred_ground.max():.3f}")

    # -- phase 2 ------------------------------------------------------------------
    section(out, "Phase 2 -- Euler vs DELSSOME (Fig. 4)")
    st = _load(args.export_dir, "benchmark_stats.csv")
    if st is None:
        out.append("  not run (no benchmark_stats.csv)")
    else:
        out.append(f"  {'scope':<22}{'n':>4}{'df':>4}{'Euler':>9}{'DELSSOME':>10}"
                   f"{'p':>9}   published p")
        for _, r in st.iterrows():
            pub = PUBLISHED.get(r.scope)
            out.append(f"  {r.scope:<22}{r.n_pair:>4}{r['df']:>4}{r.mean_euler:>9.4f}"
                       f"{r.mean_delssome:>10.4f}{r.p_value:>9.4f}   "
                       f"{f'{pub:.3f}' if pub is not None else '-'}")
        sig = st[st.p_value < 0.05]
        out.append(f"  -> {len(sig)} of {len(st)} comparison(s) significant at 0.05 "
                   f"(the paper reports none)")

    # -- phase 3 ------------------------------------------------------------------
    section(out, "Phase 3 -- cohort E/I ratios")
    ei = _load(args.export_dir, "ei_summary.csv")
    if ei is None:
        out.append("  not run (no ei_summary.csv)")
    else:
        total = int(ei.n.sum())
        out.append(f"  {total} participants across {len(ei)} datasets "
                   f"(the paper: {PUBLISHED_N})")
        out.append(f"  age {ei.age_min.min():.1f} to {ei.age_max.max():.1f} years "
                   f"(the paper: 4.5 to 98.4)")
        if total < PUBLISHED_N:
            out.append(f"  -> {PUBLISHED_N - total} fewer than the paper: phase 3 may "
                       f"still be going, or your cohort is smaller than the paper's")

    # -- phase 4 ------------------------------------------------------------------
    section(out, "Phase 4 -- GAMLSS normative trajectory (Figs. 5-6)")
    dist = _load(args.export_dir, "gamlss_dist_comparison.csv")
    cent = _load(args.export_dir, "gamlss_centiles.csv")
    if dist is None:
        out.append("  distribution search not run")
    else:
        best = dist.iloc[0]
        row = dist[dist.distribution == ADOPTED]
        out.append(f"  lowest BIC: {best.distribution} ({best.bic:.3f}) of {len(dist)} families")
        if not row.empty:
            out.append(f"  {ADOPTED} (the paper's choice): BIC {row.iloc[0].bic:.3f}, "
                       f"rank {int(row.iloc[0].bic_rank)}")
    out.append("  centiles: " + ("not fitted" if cent is None
                                 else f"{len(cent)} rows, {cent.sex.nunique()} sexes"))

    section(out, "Reminder")
    out.append("  Your participant splits are drawn locally rather than shipped, and results")
    out.append("  vary across machines. Compare distributions and conclusions, not rows --")
    out.append("  README.md section 4.")

    text = "\n".join(out) + "\n"
    print(text)
    if args.out:
        os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
        with open(args.out, "w") as f:
            f.write(text)
        print(f"Written to {args.out}")
    return 0


def build_parser():
    p = argparse.ArgumentParser(description="Summarise a replication run.")
    p.add_argument("--export-dir", required=True)
    p.add_argument("--out", default="")
    return p


def main():
    sys.exit(report(build_parser().parse_args()))


if __name__ == "__main__":
    main()
