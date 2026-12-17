import random
from pathlib import Path

import pytest

from score import check_compatible, modeler_score, read_fasta, score_pair, sp_score, tc_score

ROOT = Path(__file__).resolve().parents[1]

# Hand-computed example: s2's C moves one column to the right.
#   ref: 7 pairs (3 + 3 + 1), 3 columns with >= 2 residues
#   pred: 7 pairs (3 + 1 + 3); shared = column 1 (3) + s0:1/s1:1 + s0:2/s1:2 = 5
#   TC: only column 1 is reproduced exactly -> 1/3
REF = {"s0": "ACD", "s1": "ACD", "s2": "AC-"}
SHIFTED = {"s0": "ACD", "s1": "ACD", "s2": "A-C"}


def reorder(aln, keys):
    return {k: aln[k] for k in keys}


def test_identity_toy():
    assert score_pair(REF, REF) == dict(sp=1.0, tc=1.0, modeler=1.0)


def test_identity_real_family():
    ref = read_fasta(ROOT / "data" / "refs" / "ADF.fa")
    assert sp_score(ref, ref) == tc_score(ref, ref) == modeler_score(ref, ref) == 1.0


def test_shift_one_residue():
    s = score_pair(REF, SHIFTED)
    assert s["sp"] == pytest.approx(5 / 7)
    assert s["modeler"] == pytest.approx(5 / 7)
    assert s["tc"] == pytest.approx(1 / 3)


def test_order_invariance():
    base = score_pair(REF, SHIFTED)
    assert score_pair(REF, reorder(SHIFTED, ["s2", "s1", "s0"])) == base
    assert score_pair(reorder(REF, ["s1", "s2", "s0"]), SHIFTED) == base


def test_order_invariance_real_family():
    pred_path = ROOT / "results" / "alignments" / "clustalw" / "glob.fa"
    if not pred_path.exists():
        pytest.skip("run src/run_tools.py first")
    ref = read_fasta(ROOT / "data" / "refs" / "glob.fa")
    pred = read_fasta(pred_path)
    keys = list(pred)
    random.Random(0).shuffle(keys)
    assert score_pair(ref, reorder(pred, keys)) == score_pair(ref, pred)


def test_dot_gaps_and_case():
    pred = {"s0": "acd", "s1": "AcD", "s2": "a.C"}
    assert score_pair(REF, pred) == score_pair(REF, SHIFTED)


def test_all_gap_columns_ignored():
    padded = {k: "--" + v[:2] + "-" + v[2:] for k, v in SHIFTED.items()}
    assert score_pair(REF, padded) == score_pair(REF, SHIFTED)


def test_pair_keys_match_tuple_pairs():
    from score import alignment_columns, aligned_pairs

    pred_path = ROOT / "results" / "alignments" / "clustalw" / "glob.fa"
    if not pred_path.exists():
        pytest.skip("run src/run_tools.py first")
    ref = read_fasta(ROOT / "data" / "refs" / "glob.fa")
    pred = read_fasta(pred_path)
    ref_pairs, pred_pairs = aligned_pairs(alignment_columns(ref)), aligned_pairs(alignment_columns(pred))
    shared = len(ref_pairs & pred_pairs)
    s = score_pair(ref, pred)
    assert s["sp"] == shared / len(ref_pairs)
    assert s["modeler"] == shared / len(pred_pairs)


def test_mismatched_sequences_raise():
    with pytest.raises(ValueError):
        check_compatible(REF, {"s0": "ACD", "s1": "ACD", "s2": "AD-"})
    with pytest.raises(ValueError):
        check_compatible(REF, {"s0": "ACD", "s1": "ACD", "s3": "AC-"})
