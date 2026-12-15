# Written by Tianchu Zeng, Fang Tian and CBIG under MIT license:
# https://github.com/ThomasYeoLab/CBIG/blob/master/LICENSE.md

"""
Draw the 40 / 20 / 20 train / validation / test participant split for one dataset.

The paper's own splits cannot ship: they are lists of participant identifiers, and every
cohort is under a Data Use Agreement. This draws equivalent ones from your copy of a
cohort, with a seed, so your run is reproducible even though it is not identical to ours.

For LIFE and TCP, which are only tested on, pass ``--n-train 0 --n-val 0``.

For HCP-YA the paper drew only from participants NOT used to train the group-level model.
Pass ``--exclude`` with that list to honour the same constraint; without it, an
individual-level predictor can be validated on participants the group-level one saw.

Example::

    python scripts/CBIG_DELSSOME_indiv_draw_splits.py \\
        --ds-name ABCD --cmaes-dir cmaes \\
        --candidates all_abcd_subjects.txt --seed 1

Exits non-zero if there are too few candidates for the requested split.
"""

import argparse
import os
import sys

import numpy as np

#: The paper's split sizes, per dataset (Results, individual-level DELSSOME).
DEFAULT_SIZES = {"train": 40, "val": 20, "test": 20}
#: Where the predictor and the phase scripts look for these lists.
TARGET = "train_indiv_DELSSOME-pfic"


def read_list(path):
    with open(path) as f:
        return [line.strip() for line in f if line.strip()]


def draw(args):
    candidates = read_list(args.candidates)
    if args.exclude:
        excluded = set(read_list(args.exclude))
        kept = [s for s in candidates if s not in excluded]
        print(f"Excluded {len(candidates) - len(kept)} of {len(candidates)} candidates "
              f"listed in {args.exclude}")
        candidates = kept

    # De-duplicate but keep the file's order, so the seed alone determines the draw.
    seen, ordered = set(), []
    for s in candidates:
        if s not in seen:
            seen.add(s)
            ordered.append(s)
    if len(ordered) < len(candidates):
        print(f"[warn] dropped {len(candidates) - len(ordered)} duplicate identifier(s)")

    sizes = {"train": args.n_train, "val": args.n_val, "test": args.n_test}
    total = sum(sizes.values())
    if len(ordered) < total:
        raise SystemExit(
            f"[error] {args.ds_name}: {len(ordered)} candidate(s), but the split needs "
            f"{total} ({sizes}). Supply more, or lower --n-train / --n-val / --n-test -- "
            f"note the paper's per-dataset t-tests assume 20 test participants.")

    rng = np.random.default_rng(args.seed)
    picked = rng.permutation(np.asarray(ordered, dtype=object))
    at = 0
    for phase in ("train", "val", "test"):
        subs = sorted(picked[at:at + sizes[phase]])
        at += sizes[phase]
        out_dir = os.path.join(args.cmaes_dir, args.ds_name, TARGET, phase)
        os.makedirs(out_dir, exist_ok=True)
        out = os.path.join(out_dir, "sub_list.txt")
        if os.path.exists(out) and not args.overwrite:
            raise SystemExit(
                f"[error] {out} already exists. Re-drawing would silently invalidate every "
                f"result computed from the old split; pass --overwrite if that is what you "
                f"want.")
        with open(out, "w") as f:
            f.write("\n".join(subs) + "\n")
        print(f"  {phase:<6} {len(subs):>3} -> {out}")

    print(f"\nDrawn with seed {args.seed} from {len(ordered)} candidates. Record that seed: "
          f"it is the only thing that makes this split reproducible.")
    return 0


def build_parser():
    p = argparse.ArgumentParser(
        description="Draw a reproducible 40/20/20 split for one dataset.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--ds-name", required=True)
    p.add_argument("--candidates", required=True,
                   help="File of candidate participant IDs, one per line.")
    p.add_argument("--cmaes-dir", required=True, help="$DELSSOME_INDIV_CMAES_DIR.")
    p.add_argument("--exclude", default="",
                   help="File of participant IDs to exclude (e.g. the group-level "
                   "training participants, for HCP-YA).")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--n-train", type=int, default=DEFAULT_SIZES["train"])
    p.add_argument("--n-val", type=int, default=DEFAULT_SIZES["val"])
    p.add_argument("--n-test", type=int, default=DEFAULT_SIZES["test"])
    p.add_argument("--overwrite", action="store_true",
                   help="Replace existing sub_list.txt files.")
    return p


def main():
    sys.exit(draw(build_parser().parse_args()))


if __name__ == "__main__":
    main()
