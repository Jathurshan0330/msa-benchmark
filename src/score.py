"""Sum-of-pairs (SP), modeler and total-column (TC) scores of predicted alignments against references.

Usage: python src/score.py score-all [--methods M ...]
"""

import argparse
import math
import sys
from itertools import combinations
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
REF_DIR = ROOT / "data" / "refs"
ALN_DIR = ROOT / "results" / "alignments"
SCORES_CSV = ROOT / "results" / "scores.csv"
GAPS = set("-.")


def read_fasta(path):
    recs, cur = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                cur = line[1:].split()[0]
                if cur in recs:
                    raise ValueError(f"{path}: duplicate ID {cur}")
                recs[cur] = []
            elif line and cur is not None:
                recs[cur].append(line)
    return {k: "".join(v) for k, v in recs.items()}


def ungapped(seq):
    return "".join(c for c in seq if c not in GAPS).upper()


def check_compatible(ref, pred):
    if set(ref) != set(pred):
        raise ValueError(f"ID mismatch: ref-only {sorted(set(ref) - set(pred))}, "
                         f"pred-only {sorted(set(pred) - set(ref))}")
    for sid in ref:
        if ungapped(ref[sid]) != ungapped(pred[sid]):
            raise ValueError(f"{sid}: ungapped sequences differ between ref and pred")


def alignment_columns(aln):
    """Columns as frozensets of (seq_id, residue_index); all-gap columns are dropped."""
    lengths = {len(s) for s in aln.values()}
    if len(lengths) != 1:
        raise ValueError("alignment rows have unequal lengths")
    counters = dict.fromkeys(aln, 0)
    columns = []
    for col in range(lengths.pop()):
        entries = []
        for sid, row in aln.items():
            if row[col] not in GAPS:
                entries.append((sid, counters[sid]))
                counters[sid] += 1
        if entries:
            columns.append(frozenset(entries))
    return columns


def aligned_pairs(columns):
    pairs = set()
    for col in columns:
        pairs.update(combinations(sorted(col), 2))
    return pairs


def _ratio(num, den):
    return num / den if den else math.nan


def score_pair(ref, pred):
    """Return dict(sp, tc, modeler) for pred scored against ref (dicts of id -> aligned string)."""
    ref_cols, pred_cols = alignment_columns(ref), alignment_columns(pred)
    ref_pairs, pred_pairs = aligned_pairs(ref_cols), aligned_pairs(pred_cols)
    shared = len(ref_pairs & pred_pairs)
    ref_tc_cols = [c for c in ref_cols if len(c) >= 2]
    pred_col_set = set(pred_cols)
    return dict(
        sp=_ratio(shared, len(ref_pairs)),
        tc=_ratio(sum(c in pred_col_set for c in ref_tc_cols), len(ref_tc_cols)),
        modeler=_ratio(shared, len(pred_pairs)),
    )


def sp_score(ref, pred):
    """Fraction of reference residue pairs that pred also aligns (recall)."""
    return score_pair(ref, pred)["sp"]


def modeler_score(ref, pred):
    """Fraction of pred residue pairs that the reference also aligns (precision)."""
    return score_pair(ref, pred)["modeler"]


def tc_score(ref, pred):
    """Fraction of reference columns (>= 2 residues) reproduced exactly as a column in pred."""
    return score_pair(ref, pred)["tc"]


def score_all(methods=None):
    methods = methods or sorted(p.name for p in ALN_DIR.iterdir() if p.is_dir())
    rows, skipped = [], 0
    for method in methods:
        for path in sorted((ALN_DIR / method).glob("*.fa")):
            fam = path.stem
            ref_path = REF_DIR / f"{fam}.fa"
            if not ref_path.exists():
                print(f"warning: no reference for {fam}, skipping", file=sys.stderr)
                skipped += 1
                continue
            ref, pred = read_fasta(ref_path), read_fasta(path)
            try:
                check_compatible(ref, pred)
                rows.append(dict(family=fam, method=method, **score_pair(ref, pred)))
            except ValueError as e:
                print(f"warning: {method}/{fam}: {e}, skipping", file=sys.stderr)
                skipped += 1

    df = pd.DataFrame(rows, columns=["family", "method", "sp", "tc", "modeler"])
    df = df.sort_values(["method", "family"]).reset_index(drop=True)
    df.to_csv(SCORES_CSV, index=False)
    print(f"Wrote {len(df)} rows to {SCORES_CSV.relative_to(ROOT)} ({skipped} skipped)\n")
    summary = df.groupby("method")[["sp", "tc", "modeler"]].agg(["mean", "median"]).round(3)
    summary.insert(0, ("n", ""), df.groupby("method").size())
    print(summary.to_string())
    return df


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("score-all", help="score results/alignments/<method>/*.fa against data/refs/")
    p.add_argument("--methods", nargs="+", default=None)
    args = ap.parse_args()
    if args.cmd == "score-all":
        score_all(args.methods)


if __name__ == "__main__":
    main()
