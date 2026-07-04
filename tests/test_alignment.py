"""Unit tests for the IMGT protein text-alignment parser (no network)."""

import pytest

from hlagenie import alignment

# A minimal two-block ``*_prot.txt`` fragment. The reference is the first row;
# ``-`` means "identical to the reference", ``.`` a deletion, ``X`` unknown, and
# a short row means the trailing columns were not sequenced.
SAMPLE = """\
# file: TEST_prot.txt
 Prot              1
                   |
 A*01:01           MAVMAPRTL
 A*02:01           ----S----
 A*03:01           ---.X

 Prot              10
                   |
 A*01:01           GHSMW
 A*02:01           -----
"""


def test_empty_text_raises():
    with pytest.raises(ValueError):
        alignment.parse_prot_alignment("")


def test_non_alignment_text_raises():
    # A 404 body must not slip through as a silent, empty alignment.
    with pytest.raises(ValueError):
        alignment.parse_prot_alignment("404: Not Found")


def test_reference_and_dash_resolution():
    reference_id, parsed = alignment.parse_prot_alignment(SAMPLE)
    assert reference_id == "A*01:01"
    # reference is unchanged across both blocks
    assert parsed["A*01:01"] == "MAVMAPRTLGHSMW"
    # '-' resolves to the reference residue
    assert parsed["A*02:01"] == "MAVMSPRTLGHSMW"


def test_deletion_unknown_and_unsequenced():
    _reference_id, parsed = alignment.parse_prot_alignment(SAMPLE)
    a3 = parsed["A*03:01"]
    assert a3[3] == "."  # explicit deletion is preserved
    assert a3[4] == "X"  # unknown residue is preserved
    # A*03:01's first block row ended early -> trailing columns unsequenced,
    # and it is absent from the second block -> also unsequenced there.
    assert set(a3[5:]) == {alignment.UNSEQUENCED}
