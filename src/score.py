"""Sum-of-pairs (SP), modeler and total-column (TC) scores of predicted alignments against references.

Usage: python src/score.py score-all [--methods M ...] [--dataset {homstrad,balibase}]
"""

import argparse
import math
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATASETS = {
    "homstrad": dict(refs=ROOT / "data" / "refs", results=ROOT / "results"),
    "balibase": dict(refs=ROOT / "data" / "balibase" / "refs", results=ROOT / "results" / "balibase"),
}
REF_DIR = DATASETS["homstrad"]["refs"]
ALN_DIR = DATASETS["homstrad"]["results"] / "alignments"
SCORES_CSV = DATASETS["homstrad"]["results"] / "scores.csv"
GAPS = set("-.")


def set_dataset(name):
    global REF_DIR, ALN_DIR, SCORES_CSV
    REF_DIR = DATASETS[name]["refs"]
    ALN_DIR = DATASETS[name]["results"] / "alignments"
    SCORES_CSV = DATASETS[name]["results"] / "scores.csv"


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


def _pair_keys(columns, offsets, n_residues):
    """Aligned residue pairs as unique int64 keys (global index a < b encoded as a * n_residues + b).

    Equivalent to aligned_pairs(), but large families (100+ sequences) produce millions of pairs, which
    is too slow and memory-hungry as a set of Python tuples.
    """
    chunks, triu = [], {}
    for col in columns:
        n = len(col)
        if n < 2:
            continue
        ids = np.sort(np.fromiter((offsets[sid] + i for sid, i in col), dtype=np.int64, count=n))
        if n not in triu:
            triu[n] = np.triu_indices(n, 1)
        a, b = triu[n]
        chunks.append(ids[a] * n_residues + ids[b])
    return np.concatenate(chunks) if chunks else np.empty(0, dtype=np.int64)


def _ratio(num, den):
    return num / den if den else math.nan


def score_pair(ref, pred):
    """Return dict(sp, tc, modeler) for pred scored against ref (dicts of id -> aligned string)."""
    ref_cols, pred_cols = alignment_columns(ref), alignment_columns(pred)
    offsets, n_residues = {}, 0
    for sid in sorted(ref):
        offsets[sid] = n_residues
        n_residues += sum(c not in GAPS for c in ref[sid])
    ref_pairs = _pair_keys(ref_cols, offsets, n_residues)
    pred_pairs = _pair_keys(pred_cols, offsets, n_residues)
    shared = len(np.intersect1d(ref_pairs, pred_pairs, assume_unique=True))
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
    if SCORES_CSV.exists():
        kept = pd.read_csv(SCORES_CSV)
        df = pd.concat([kept[~kept.method.isin(methods)], df], ignore_index=True)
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
    p.add_argument("--dataset", choices=list(DATASETS), default="homstrad")
    args = ap.parse_args()
    if args.cmd == "score-all":
        set_dataset(args.dataset)
        score_all(args.methods)


if __name__ == "__main__":
    main()
