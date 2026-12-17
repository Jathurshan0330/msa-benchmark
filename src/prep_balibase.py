"""Clean the ARIES-packaged BAliBASE 3 reference sets and compute per-set statistics.

Reads  <aries>/datasets/BAliBASE/inputs/<set>.fasta and reference_outputs/<set>.aln (plain FASTA)
Writes data/balibase/inputs/<set>.fa, data/balibase/refs/<set>.fa, data/balibase/id_map.csv,
       data/balibase/set_stats.csv
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from prep import mean_pid, write_fasta

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "balibase"
GAPS = "-."
CATEGORIES = {"BB11": "RV11", "BB12": "RV12", "BB20": "RV20", "BB30": "RV30", "BB40": "RV40", "BB50": "RV50"}
SIZE_BINS, SIZE_LABELS = [3, 9, 24, 49, np.inf], ["4-9", "10-24", "25-49", ">=50"]


def read_fasta(path):
    recs, cur = [], None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                cur = [line[1:].split()[0], []]
                recs.append(cur)
            elif line and cur is not None:
                cur[1].append(line)
    return [(rid, "".join(chunks).upper()) for rid, chunks in recs]


def fail(name, msg):
    sys.exit(f"[{name}] {msg}")


def process_set(name, inp_path, ref_path):
    inputs = [(rid, "".join(c for c in s if c not in GAPS)) for rid, s in read_fasta(inp_path)]
    refs = [(rid, s.replace(".", "-")) for rid, s in read_fasta(ref_path)]

    in_ids = [rid for rid, _ in inputs]
    ref_map = dict(refs)
    if len(set(in_ids)) != len(in_ids):
        fail(name, "duplicate IDs in input")
    if len(ref_map) != len(refs):
        fail(name, "duplicate IDs in reference")
    if set(in_ids) != set(ref_map):
        fail(name, f"ID mismatch: input-only {set(in_ids) - set(ref_map)}, ref-only {set(ref_map) - set(in_ids)}")
    aln_lens = {len(s) for s in ref_map.values()}
    if len(aln_lens) != 1:
        fail(name, f"reference rows have unequal lengths {sorted(aln_lens)}")
    for rid, seq in inputs:
        if not seq.isalpha():
            fail(name, f"{rid}: unexpected characters {set(c for c in seq if not c.isalpha())}")
        if ref_map[rid].replace("-", "") != seq:
            fail(name, f"{rid}: reference with gaps removed != input")

    new_ids = {rid: f"s{i}" for i, rid in enumerate(in_ids)}
    new_inputs = [(new_ids[rid], seq) for rid, seq in inputs]
    new_refs = [(new_ids[rid], ref_map[rid]) for rid in in_ids]

    lens = np.array([len(s) for _, s in inputs])
    stats = dict(
        set=name,
        category=CATEGORIES[name[:4]],
        n_seqs=len(inputs),
        mean_len=float(lens.mean()),
        max_len=int(lens.max()),
        total_residues=int(lens.sum()),
        mean_pid=mean_pid([s for _, s in new_refs]),
    )
    id_rows = [{"set": name, "new_id": new_ids[rid], "original_id": rid} for rid in in_ids]
    return new_inputs, new_refs, stats, id_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aries", type=Path, default=ROOT.parent / "ARIES")
    args = ap.parse_args()

    src = args.aries / "datasets" / "BAliBASE"
    inp_dir, ref_dir = src / "inputs", src / "reference_outputs"
    (OUT / "inputs").mkdir(parents=True, exist_ok=True)
    (OUT / "refs").mkdir(parents=True, exist_ok=True)

    inp_files = sorted(inp_dir.glob("*.fasta"))
    stats_rows, id_rows = [], []
    for inp_path in inp_files:
        name = inp_path.stem
        ref_path = ref_dir / f"{name}.aln"
        if not ref_path.exists():
            print(f"warning: no reference for {name}, skipping", file=sys.stderr)
            continue
        if name[:4] not in CATEGORIES:
            fail(name, "unknown category prefix")
        new_inputs, new_refs, stats, ids = process_set(name, inp_path, ref_path)
        write_fasta(OUT / "inputs" / f"{name}.fa", new_inputs)
        write_fasta(OUT / "refs" / f"{name}.fa", new_refs)
        stats_rows.append(stats)
        id_rows.extend(ids)

    df = pd.DataFrame(stats_rows)
    df["size_bin"] = pd.cut(df.n_seqs, SIZE_BINS, labels=SIZE_LABELS)
    df.to_csv(OUT / "set_stats.csv", index=False)
    pd.DataFrame(id_rows).to_csv(OUT / "id_map.csv", index=False)

    print(f"Scanned {len(inp_files)} sets; kept {len(df)}\n")
    print("Sets per category:")
    print(df.category.value_counts().sort_index().to_string(), "\n")
    print("Sets per size bin:")
    print(df.size_bin.value_counts().reindex(SIZE_LABELS).to_string(), "\n")
    print("Category x size bin:")
    print(pd.crosstab(df.category, df.size_bin, margins=True).to_string(), "\n")
    q = df[["n_seqs", "mean_len", "max_len", "mean_pid"]].quantile([0, 0.25, 0.5, 0.75, 1.0])
    q.index = ["min", "25%", "50%", "75%", "max"]
    print(q.round(1).to_string())


if __name__ == "__main__":
    main()
