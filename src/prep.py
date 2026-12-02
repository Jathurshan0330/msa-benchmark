"""Clean the ARIES-packaged HOMSTRAD families and compute per-family statistics.

Reads  <aries>/datasets/HOMSTRAD/inputs/<fam>.fasta and reference_outputs/<fam>.aln
Writes data/inputs/<fam>.fa, data/refs/<fam>.fa, data/id_map.csv, data/family_stats.csv
"""

import argparse
import sys
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MIN_SEQS = 3


def read_pir(path):
    """Parse '>P1;<id>' records with wrapped sequence lines. Returns [(id, seq)] in file order."""
    records = []
    cur_id, chunks = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    records.append((cur_id, "".join(chunks)))
                header = line[1:].strip()
                cur_id = header.split(";", 1)[1].strip() if header.startswith("P1;") else header
                chunks = []
            else:
                chunks.append(line)
    if cur_id is not None:
        records.append((cur_id, "".join(chunks)))
    return [(rid, "".join(seq.split()).replace("*", "").upper()) for rid, seq in records]


def clean_input(seq):
    return seq.replace("/", "")


def clean_ref(seq):
    return seq.replace("/", "-")


def write_fasta(path, records, width=60):
    with open(path, "w") as fh:
        for rid, seq in records:
            fh.write(f">{rid}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def mean_pid(ref_rows):
    arrs = [np.frombuffer(r.encode(), dtype=np.uint8) for r in ref_rows]
    gap = ord("-")
    pids = []
    for a, b in combinations(arrs, 2):
        both = (a != gap) & (b != gap)
        n = both.sum()
        if n == 0:
            continue
        pids.append(100.0 * (a[both] == b[both]).sum() / n)
    return float(np.mean(pids)) if pids else float("nan")


def fail(fam, msg):
    sys.exit(f"[{fam}] {msg}")


def process_family(fam, inp_path, ref_path):
    inputs = [(rid, clean_input(s)) for rid, s in read_pir(inp_path)]
    refs = [(rid, clean_ref(s)) for rid, s in read_pir(ref_path)]
    if len(inputs) < MIN_SEQS:
        return None

    in_ids = [rid for rid, _ in inputs]
    ref_map = dict(refs)
    if len(set(in_ids)) != len(in_ids):
        fail(fam, "duplicate IDs in input")
    if len(ref_map) != len(refs):
        fail(fam, "duplicate IDs in reference")
    if set(in_ids) != set(ref_map):
        fail(fam, f"ID mismatch: input-only {set(in_ids) - set(ref_map)}, "
                  f"ref-only {set(ref_map) - set(in_ids)}")
    aln_lens = {len(s) for s in ref_map.values()}
    if len(aln_lens) != 1:
        fail(fam, f"reference rows have unequal lengths {sorted(aln_lens)}")
    for rid, seq in inputs:
        if not seq.isalpha():
            fail(fam, f"{rid}: unexpected characters in input {set(c for c in seq if not c.isalpha())}")
        if ref_map[rid].replace("-", "") != seq:
            fail(fam, f"{rid}: reference with gaps removed != input")

    new_ids = {rid: f"s{i}" for i, rid in enumerate(in_ids)}
    new_inputs = [(new_ids[rid], seq) for rid, seq in inputs]
    new_refs = [(new_ids[rid], ref_map[rid]) for rid in in_ids]

    lens = np.array([len(s) for _, s in inputs])
    stats = dict(
        family=fam,
        n_seqs=len(inputs),
        mean_len=float(lens.mean()),
        min_len=int(lens.min()),
        max_len=int(lens.max()),
        total_residues=int(lens.sum()),
        ref_aln_len=aln_lens.pop(),
        mean_pid=mean_pid([s for _, s in new_refs]),
    )
    id_rows = [dict(family=fam, new_id=new_ids[rid], original_id=rid) for rid in in_ids]
    return new_inputs, new_refs, stats, id_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--aries", type=Path, default=ROOT.parent / "ARIES")
    args = ap.parse_args()

    src = args.aries / "datasets" / "HOMSTRAD"
    inp_dir, ref_dir = src / "inputs", src / "reference_outputs"
    out_inp, out_ref = ROOT / "data" / "inputs", ROOT / "data" / "refs"
    out_inp.mkdir(parents=True, exist_ok=True)
    out_ref.mkdir(parents=True, exist_ok=True)

    inp_files = sorted(inp_dir.glob("*.fasta"))
    stats_rows, id_rows = [], []
    for inp_path in inp_files:
        fam = inp_path.stem
        ref_path = ref_dir / f"{fam}.aln"
        if not ref_path.exists():
            print(f"warning: no reference for {fam}, skipping", file=sys.stderr)
            continue
        result = process_family(fam, inp_path, ref_path)
        if result is None:
            continue
        new_inputs, new_refs, stats, ids = result
        write_fasta(out_inp / f"{fam}.fa", new_inputs)
        write_fasta(out_ref / f"{fam}.fa", new_refs)
        stats_rows.append(stats)
        id_rows.extend(ids)

    stats_df = pd.DataFrame(stats_rows)
    stats_df.to_csv(ROOT / "data" / "family_stats.csv", index=False)
    pd.DataFrame(id_rows).to_csv(ROOT / "data" / "id_map.csv", index=False)

    print(f"Scanned {len(inp_files)} families; kept {len(stats_df)} with >= {MIN_SEQS} sequences")
    q = stats_df[["n_seqs", "mean_len", "mean_pid"]].quantile([0, 0.25, 0.5, 0.75, 1.0])
    q.index = ["min", "25%", "50%", "75%", "max"]
    print(q.round(1).to_string())


if __name__ == "__main__":
    main()
