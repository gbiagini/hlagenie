"""Offline tests for the imputation of unsequenced residues.

These build their own alignments, so they need no network and no cache.
"""

import pytest

from hlagenie.impute import (
    METHODS,
    STATE_IMPUTED,
    decode_confidence,
    encode_confidence,
    encode_locus,
    first_field,
    has_expression_suffix,
    impute_locus,
    runs,
)
from hlagenie.load import parse_alignment_txt

# A synthetic locus. The first row is the reference, "-" means "same as the
# reference", "*" means not sequenced and "." means a gap, exactly as in the
# IPD-IMGT/HLA alignment files.
ALIGNMENT = """
HLA

 Prot    -2

 ZZ*01:01:01   MA KLMN PQRS
 ZZ*01:02:01   -- ---- ----
 ZZ*01:03:01   -- -T-- ----
 ZZ*02:01:01   ** ---W ----
 ZZ*02:02:01   ** ---W ----
 ZZ*03:01:01   -- ---- --..
 ZZ*04:01:01   -- ----
"""


def parsed():
    return parse_alignment_txt(ALIGNMENT.splitlines())


def test_parser_resolves_dashes_against_the_reference():
    seqs, _ = parsed()

    assert seqs["ZZ*01:01:01"] == "MAKLMNPQRS"
    assert seqs["ZZ*01:02:01"] == "MAKLMNPQRS"
    assert seqs["ZZ*01:03:01"] == "MAKTMNPQRS"


def test_parser_distinguishes_unknown_gap_and_absent():
    seqs, states = parsed()

    # not sequenced
    assert states["ZZ*02:01:01"][:2] == "**"
    # a deletion is known sequence, not missing sequence
    assert seqs["ZZ*03:01:01"][-2:] == "--"
    assert states["ZZ*03:01:01"][-2:] == ".."
    # a short row is absent at the end, not gapped
    assert states["ZZ*04:01:01"][-4:] == "XXXX"


def test_runs_groups_contiguous_columns():
    assert runs([0, 1, 2, 7, 8, 11]) == [(0, 3), (7, 9), (11, 12)]
    assert runs([]) == []


def test_first_field():
    assert first_field("A*02:01:01:02L") == "A*02"


def test_confidence_round_trip():
    values = [0.0, 0.25, 0.5, 1.0]
    decoded = decode_confidence(encode_confidence(values))

    assert len(decoded) == len(values)
    for original, result in zip(values, decoded):
        assert abs(original - result) < 0.02


def test_confidence_is_clamped():
    assert decode_confidence(encode_confidence([-1.0, 2.0])) == [0.0, 1.0]


@pytest.mark.parametrize("method", METHODS)
def test_known_residues_are_never_changed(method):
    seqs, states = parsed()
    imputed, new_states, _ = impute_locus(seqs, states, method, min_overlap=1)

    for allele, sequence in seqs.items():
        assert len(imputed[allele]) == len(sequence)
        for i, state in enumerate(states[allele]):
            if state != "*":
                assert imputed[allele][i] == sequence[i]
                assert new_states[allele][i] == state


@pytest.mark.parametrize("method", METHODS)
def test_unsequenced_positions_are_filled_and_flagged(method):
    seqs, states = parsed()
    imputed, new_states, confidence = impute_locus(seqs, states, method, min_overlap=1)

    # every donor carries M and A, so that is what the missing columns get
    assert imputed["ZZ*02:01:01"][:2] == "MA"
    assert new_states["ZZ*02:01:01"][:2] == STATE_IMPUTED * 2
    assert "*" not in new_states["ZZ*02:01:01"]

    for value in decode_confidence(confidence["ZZ*02:01:01"]):
        assert 0.0 <= value <= 1.0


def test_absent_columns_are_not_filled():
    seqs, states = parsed()
    imputed, new_states, _ = impute_locus(seqs, states, "segment_knn", min_overlap=1)

    assert new_states["ZZ*04:01:01"][-4:] == "XXXX"
    assert imputed["ZZ*04:01:01"][-4:] == seqs["ZZ*04:01:01"][-4:]


def test_no_allele_is_dropped():
    seqs, states = parsed()
    imputed, new_states, confidence = impute_locus(
        seqs, states, "segment_knn", min_overlap=1
    )

    assert set(imputed) == set(seqs)
    assert set(new_states) == set(seqs)
    assert set(confidence) == set(seqs)


def test_family_fallback_fills_when_no_distance_can_be_measured():
    """An allele with too little sequence still gets its family's consensus

    With min_overlap above the number of columns these alleles share, no
    donor is measurable.
    """

    seqs, states = parsed()
    imputed, new_states, _ = impute_locus(seqs, states, "segment_knn", min_overlap=1000)

    assert imputed["ZZ*02:01:01"][:2] == "MA"
    assert new_states["ZZ*02:01:01"][:2] == STATE_IMPUTED * 2


def test_has_expression_suffix():
    assert has_expression_suffix("A*01:04:01:01N")
    assert has_expression_suffix("B*15:245:01Q")
    assert not has_expression_suffix("A*02:01:01:01")


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("min_overlap", [1, 1000])
def test_suffixed_alleles_are_not_imputed(method, min_overlap):
    text = ALIGNMENT.replace("ZZ*02:02:01 ", "ZZ*02:02:01N")
    seqs, states = parse_alignment_txt(text.splitlines())
    imputed, new_states, confidence = impute_locus(
        seqs, states, method, min_overlap=min_overlap
    )

    assert imputed["ZZ*02:02:01N"] == seqs["ZZ*02:02:01N"]
    assert new_states["ZZ*02:02:01N"] == states["ZZ*02:02:01N"]
    assert decode_confidence(confidence["ZZ*02:02:01N"])[:2] == [0.0, 0.0]
    # the unsuffixed allele beside it is still filled
    assert new_states["ZZ*02:01:01"][:2] == STATE_IMPUTED * 2


def test_encode_locus_rejects_ragged_input():
    with pytest.raises(ValueError):
        encode_locus({"A*01:01": "MAK"}, {"A*01:01": ".."})


def test_unknown_method_is_rejected():
    seqs, states = parsed()
    with pytest.raises(ValueError):
        impute_locus(seqs, states, "not_a_method")


GAP_ALIGNMENT = """
 ZZ*01:01:01        MAC ..DEF
 ZZ*01:02:01        --- WY---
 ZZ*01:03:01        *** ..***
 ZZ*01:04:01        --- ..***
 ZZ*01:05:01        *** ..---
 ZZ*01:06:01        --* WY---
 ZZ*01:07:01        --. ..***
 ZZ*01:08:01        --- -----
"""


def test_reference_gap_beside_unsequenced_residue_is_unsequenced():
    seqs, states = parse_alignment_txt(GAP_ALIGNMENT.splitlines())

    # the file prints "." at a reference gap even where nothing was sequenced
    assert states["ZZ*01:03:01"] == "********"
    assert states["ZZ*01:04:01"] == "...*****"
    assert states["ZZ*01:05:01"] == "*****..."
    # sequenced on both sides: the gap is real, written "." or "-"
    assert states["ZZ*01:01:01"] == states["ZZ*01:08:01"] == "........"
    # a known insertion stays, and so does a deleted reference residue
    assert states["ZZ*01:06:01"] == "..*....."
    assert states["ZZ*01:07:01"] == "...*****"
    assert seqs["ZZ*01:03:01"] == "--------"
