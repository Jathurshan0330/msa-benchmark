"""Center-star multiple sequence alignment (Gusfield, 1993).

Algorithm
---------
1. Align every pair of sequences globally and pick as the *center* the sequence whose summed pairwise
   score to all others is highest (ties go to the earliest sequence in the input).
2. Align every other sequence to the center.
3. Merge the pairwise alignments into one MSA using the rule "once a gap, always a gap": a gap that any
   pairwise alignment puts into the center is kept in the MSA, and every other sequence gets a gap in
   that column unless it has its own inserted residue there. Residues inserted at the same position by
   different sequences are left-justified in a shared block of columns, as wide as the longest insertion.

Scoring
-------
Global alignment with BLOSUM62, gap open -10, gap extend -0.5 (Biopython's PairwiseAligner adds the
open score for the first gap position and the extend score for each further one), and free end gaps
(end_gap_score = 0), as in EMBOSS needle with its default end-gap settings.

Cost
----
Choosing the center needs all k(k-1)/2 pairwise alignments, each O(L^2) for length L, so O(k^2 L^2) time.
Aligning to the center adds O(k L^2), and the merge is O(k * alignment length).

Guarantee
---------
Gusfield's bound (the sum-of-pairs cost of the center-star MSA is at most 2 - 2/k times the optimum)
holds for a distance-based cost that obeys the triangle inequality. A similarity matrix such as BLOSUM62
does not define such a distance, so here the bound motivates the method but is not formally guaranteed.

Usage: python src/center_star.py IN.fa OUT.fa
"""

import argparse
from itertools import combinations

from Bio.Align import PairwiseAligner, substitution_matrices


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
    return {k: "".join(v).upper() for k, v in recs.items()}


def write_fasta(path, records, width=60):
    with open(path, "w") as fh:
        for sid, seq in records.items():
            fh.write(f">{sid}\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i:i + width] + "\n")


def make_aligner():
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5
    aligner.end_gap_score = 0
    return aligner


def choose_center(seqs, aligner):
    """Return (center_id, totals) where totals[id] is the summed pairwise score of id to all others."""
    totals = dict.fromkeys(seqs, 0.0)
    for a, b in combinations(seqs, 2):
        s = aligner.score(seqs[a], seqs[b])
        totals[a] += s
        totals[b] += s
    best = max(totals.values())
    center = next(sid for sid in seqs if totals[sid] == best)
    return center, totals


def pairwise_to_center(center_seq, other_seq, aligner):
    """Project the optimal alignment of other_seq to center_seq onto center positions.

    inserts[i]: residues of other that sit in gap columns just before center residue i
                (i = len(center_seq) collects residues after the last center residue).
    matched[i]: the character of other aligned to center residue i (a residue or "-").
    """
    aln = aligner.align(center_seq, other_seq)[0]
    c_row, o_row = aln[0], aln[1]
    inserts = [[] for _ in range(len(center_seq) + 1)]
    matched = []
    i = 0
    for c, o in zip(c_row, o_row):
        if c == "-":
            inserts[i].append(o)
        else:
            matched.append(o)
            i += 1
    assert i == len(center_seq) and len(matched) == len(center_seq)
    return ["".join(x) for x in inserts], matched


def center_star(seqs, center_id=None, aligner=None):
    """Align seqs ({id: sequence}) and return {id: aligned row} in the input order."""
    aligner = aligner or make_aligner()
    if len(seqs) == 1:
        return dict(seqs)
    if center_id is None:
        center_id, _ = choose_center(seqs, aligner)
    center = seqs[center_id]
    others = [sid for sid in seqs if sid != center_id]
    proj = {sid: pairwise_to_center(center, seqs[sid], aligner) for sid in others}

    width = [max(len(proj[sid][0][i]) for sid in others) for i in range(len(center) + 1)]
    rows = {sid: [] for sid in seqs}
    for i in range(len(center) + 1):
        if width[i]:
            rows[center_id].append("-" * width[i])
            for sid in others:
                ins = proj[sid][0][i]
                rows[sid].append(ins + "-" * (width[i] - len(ins)))
        if i < len(center):
            rows[center_id].append(center[i])
            for sid in others:
                rows[sid].append(proj[sid][1][i])
    return {sid: "".join(rows[sid]) for sid in seqs}


def main():
    ap = argparse.ArgumentParser(description="Center-star MSA (Gusfield 1993)")
    ap.add_argument("infile")
    ap.add_argument("outfile")
    args = ap.parse_args()
    write_fasta(args.outfile, center_star(read_fasta(args.infile)))


if __name__ == "__main__":
    main()
