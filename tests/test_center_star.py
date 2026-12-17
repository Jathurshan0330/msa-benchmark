from pathlib import Path

import pytest

from center_star import center_star, choose_center, make_aligner, pairwise_to_center, read_fasta

ROOT = Path(__file__).resolve().parents[1]

CENTER = "MKVLAGTPEEHHHHWWWWAC"
X = "MKVLAGTPEEGGGGHHHHWWWWAC"
Y = "MKVLAGTPEEGGHHHHWWWWAC"


@pytest.fixture(scope="module")
def aligner():
    return make_aligner()


def test_identical_sequences_have_no_gaps():
    seqs = {"s0": CENTER, "s1": CENTER, "s2": CENTER}
    assert center_star(seqs) == seqs


def test_center_is_the_middle_sequence(aligner):
    # Y differs from CENTER by a 2-residue insertion and from X by a 2-residue deletion, so it lies
    # between them; CENTER and X are 4 residues apart.
    center, totals = choose_center({"c": CENTER, "x": X, "y": Y}, aligner)
    assert center == "y"
    assert totals["y"] == max(totals.values())


def test_insertion_lands_in_the_right_slot(aligner):
    inserts, matched = pairwise_to_center(CENTER, X, aligner)
    assert inserts[10] == "GGGG"
    assert all(ins == "" for i, ins in enumerate(inserts) if i != 10)
    assert "".join(matched) == CENTER


def test_merge_of_different_length_insertions():
    aln = center_star({"c": CENTER, "x": X, "y": Y}, center_id="c")
    assert aln["c"] == "MKVLAGTPEE----HHHHWWWWAC"
    assert aln["x"] == "MKVLAGTPEEGGGGHHHHWWWWAC"
    assert aln["y"] == "MKVLAGTPEEGG--HHHHWWWWAC"


@pytest.mark.parametrize("family", ["ADF", "glob", "ABC_tran"])
def test_real_families(family):
    seqs = read_fasta(ROOT / "data" / "inputs" / f"{family}.fa")
    aln = center_star(seqs)
    assert list(aln) == list(seqs)
    assert len({len(row) for row in aln.values()}) == 1
    for sid, row in aln.items():
        assert row.replace("-", "") == seqs[sid]
    n_cols = len(next(iter(aln.values())))
    assert all(any(row[j] != "-" for row in aln.values()) for j in range(n_cols))
