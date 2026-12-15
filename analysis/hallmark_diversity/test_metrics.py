import sys
from pathlib import Path

import pytest
from Bio import Align

sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyze import length_stats, similarity


def aligner():
    a = Align.PairwiseAligner()
    a.mode = 'global'
    a.match_score = 0
    a.mismatch_score = -1
    a.open_gap_score = -1
    a.extend_gap_score = -1
    return a


def test_weighted_lengths_are_not_unweighted_distinct_lengths():
    d = length_stats({8: 98, 12: 1, 25: 1})
    assert d['n'] == 100
    assert d['mean'] == pytest.approx(8.21)
    assert d['median'] == d['p95'] == 8
    assert d['maximum'] == 25
    assert d['mode'] == 8


def test_similarity_counts_identical_cdrs_on_distinct_domains():
    d = similarity([{'cdr1': 'AAAA'}, {'cdr1': 'AAAA'}, {'cdr1': 'AAAT'}], 'FERG', 'cdr1', aligner())
    assert d['pairs'] == 3
    assert d['mean'] == pytest.approx((1 + .75 + .75) / 3)
    assert d['same_length_identity'] == d['mean']


def test_insertions_are_penalized_and_not_silently_truncated():
    d = similarity([{'cdr3': 'AAAA'}, {'cdr3': 'AAAAA'}], 'FERG', 'cdr3', aligner())
    assert d['mean'] == pytest.approx(.8)
    assert d['same_length_pairs'] == 0
    assert d['same_length_identity'] is None


def test_empty_cdrs_are_not_reported_as_identical_pairs():
    d = similarity([{'cdr2': ''}, {'cdr2': ''}, {'cdr2': 'A'}], 'FERG', 'cdr2', aligner())
    assert d['sample_domains'] == 1
    assert d['pairs'] == 0 and d['mean'] is None


def test_long_cdr3_insertions_survive_numbering():
    import antpack
    sequence = 'QVQLQESGGGLVQTGGSLRLSCKASGRAFARYDLAWSRQAPGKQREFVASIGVTRNPPYYSGSVKGRFTVSRDNAKETVYLQMNDLKPEDSAVYYCAAKDASVTVATIEDYPYWGRGTQVTVSS'
    a = antpack.SingleChainAnnotator(chains=['H'], scheme='imgt')
    domain, positions, _, _ = a.trim_alignment(sequence, a.analyze_seq(sequence))
    labels = a.assign_cdr_labels(positions, 'H')
    cdr3 = ''.join(x for x, label in zip(domain, labels) if label == 'cdr3')
    assert cdr3 == 'AAKDASVTVATIEDYPY'
    assert len(cdr3) > 13
