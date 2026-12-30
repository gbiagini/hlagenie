"""Offline tests for position handling. All sequences are synthetic."""

import pytest

from hlagenie.genie import GENIE
from hlagenie.misc import remove_reference_gaps

#       leader  mature (one internal reference gap, two extension columns)
REF = "MK" + "AC-DE" + "--"


@pytest.mark.parametrize(
    ("sequence", "expected", "case"),
    [
        (REF, "MKACDE", "reference"),
        ("MKACWDE--", "MKACDE", "internal insertion is dropped"),
        ("MKA--DE--", "MKA-DE", "deletion is kept as a gap"),
        ("--AC-D---", "--ACD-", "unsequenced residues are kept as gaps"),
        ("MKAC-DEGH", "MKACDEGH", "C-terminal extension is kept"),
        ("MKACWDEGH", "MKACDEGH", "insertion dropped, extension kept"),
    ],
)
def test_remove_reference_gaps(sequence, expected, case):
    assert remove_reference_gaps(sequence, REF) == expected, case


def test_remove_reference_gaps_rejects_unequal_lengths():
    with pytest.raises(ValueError, match="columns"):
        remove_reference_gaps("MKAC", REF)


@pytest.fixture
def genie():
    # build the object without downloading anything
    g = object.__new__(GENIE)
    g.db_connection = None
    g.ungap = True
    g.full_seqs = {"X*01:01": "MKACDE", "X*02:01": "MKACDEGH"}
    g.seqs = {"X*01:01": "ACDE", "X*02:01": "ACDEGH"}
    g.nuc_seqs = {"X*01:01": "ATGAAA"}
    g.full_states = {"X*01:01": "......", "X*02:01": "........"}
    g.states = {"X*01:01": "....", "X*02:01": "......"}
    g.leader_lengths = {"X": 2}
    return g


def test_mature_positions(genie):
    assert genie.getAA("X*01:01", 1) == "A"
    assert genie.getAA("X*01:01", 4) == "E"
    assert genie.getAA("X*02:01", 6) == "H"


def test_leader_positions(genie):
    assert genie.getAA("X*01:01", -1) == "K"
    assert genie.getAA("X*01:01", -2) == "M"


@pytest.mark.parametrize("position", [0, -3, 5, 1.0, "1", True, None])
def test_invalid_positions_raise(genie, position):
    with pytest.raises(ValueError, match="not valid"):
        genie.getAA("X*01:01", position)


def test_error_message_names_valid_range(genie):
    with pytest.raises(ValueError, match=r"-2\.\.-1 and 1\.\.4"):
        genie.getAA("X*01:01", 0)


def test_peptide(genie):
    assert genie.getPeptide("X*01:01", 1, 4) == "ACDE"
    assert genie.getPeptide("X*01:01", 2, 2) == "C"
    assert genie.getPeptide("X*01:01", -2, -1) == "MK"


def test_peptide_spans_leader_boundary_without_position_zero(genie):
    assert genie.getPeptide("X*01:01", -1, 2) == "KAC"
    assert genie.getPeptide("X*01:01", -2, 4) == "MKACDE"


@pytest.mark.parametrize(("start", "stop"), [(3, 2), (0, 2), (-1, 0), (1, 5), (-3, 1)])
def test_invalid_peptides_raise(genie, start, stop):
    with pytest.raises(ValueError):
        genie.getPeptide("X*01:01", start, stop)


def test_epitope(genie):
    assert genie.getEpitope("X*01:01", [-1, 1, 4]) == "-1K_1A_4E"


def test_position_mismatch_in_extension_raises_for_shorter_allele(genie):
    assert genie.isPositionMismatched("X*01:01", "X*02:01", 4) is False
    with pytest.raises(ValueError, match="not valid"):
        genie.isPositionMismatched("X*01:01", "X*02:01", 5)


def test_nucleotide_positions(genie):
    assert genie.getNuc("X*01:01", 1) == "A"
    assert genie.getNuc("X*01:01", 6) == "A"


@pytest.mark.parametrize("position", [0, -1, 7])
def test_invalid_nucleotide_positions_raise(genie, position):
    with pytest.raises(ValueError, match="not valid"):
        genie.getNuc("X*01:01", position)


def test_indels_are_not_mismatches(genie):
    genie.full_seqs["X*03:01"] = "MKA-DE"
    genie.full_states["X*03:01"] = "......"
    genie.seqs["X*03:01"] = "A-DE"
    genie.states["X*03:01"] = "...."

    # position 2 is C in X*01:01 and deleted in X*03:01
    assert genie.isPositionMismatched("X*01:01", "X*03:01", 2) is False
    assert genie.isPositionMismatched("X*03:01", "X*01:01", 2) is False


@pytest.mark.parametrize(
    ("donor", "recipient", "expected"),
    [
        ("CC", "--", 0),  # every difference is an indel
        ("--", "CC", 0),
        ("C-", "SS", 1),  # only the donor residue is compared
        ("CC", "-C", 0),
        ("CC", "-S", 2),  # still a substitution against the recipient's S
        ("CS", "SS", 1),
    ],
)
def test_count_ignores_gaps(genie, donor, recipient, expected):
    assert genie.countAAMismatches(*donor, *recipient) == expected


def test_getnuc_names(genie):
    genie.nuc_seqs = {
        "X*01:01:01:01": "ATG",
        "X*01:01:01:02": "CTG",
        "X*01:02:01N": "GTG",
        "X*01:02:02": "TTG",
    }

    # a full name is its own sequence, a shorter one the first under it
    assert genie.getNuc("X*01:01:01:02", 1) == "C"
    assert genie.getNuc("X*01:01", 1) == "A"
    assert genie.getNuc("X*01:01:01", 1) == "A"
    # an expression suffix is never dropped or added
    assert genie.getNuc("X*01:02", 1) == "T"
    assert genie.getNuc("X*01:02N", 1) == "G"
    with pytest.raises(KeyError, match="X\\*01:03"):
        genie.getNuc("X*01:03", 1)


@pytest.mark.parametrize("position", [0, -3, 5, 1.0, "1", True, None])
def test_unknown_and_peptide_validate_positions(genie, position):
    with pytest.raises(ValueError):
        genie.isUnknown("X*01:01", position)
    with pytest.raises(ValueError):
        genie.getPeptide("X*01:01", position, 2)
    with pytest.raises(ValueError):
        genie.getPeptide("X*01:01", 1, position)


def test_unknown_uses_leader_states(genie):
    allele = "X*01:01"
    genie.full_states[allele] = "*....i"
    assert genie.isUnknown(allele, -2)
    assert not genie.isUnknown(allele, -1)
    assert not genie.isUnknown(allele, 1)
    assert genie.isUnknown(allele, 4)
    assert genie.isUnknown(allele, 1, "full")
    assert not genie.isUnknown(allele, -1, "full")
    assert genie.isUnknown(allele, 6, "full")
