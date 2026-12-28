"""Tests that an unsequenced residue is not treated as a gap.

These build a cache for release 3.66.0, so they need the network.
"""

import pytest

import hlagenie
from hlagenie.impute import STATE_IMPUTED, has_expression_suffix


@pytest.fixture(scope="module")
def genie():
    return hlagenie.init("3660")


def test_unsequenced_residues_are_not_mismatches(genie):
    """C*01:11 differs from C*01:02 at one known position, not seventy

    C*01:11 is typed over the ARD only. Reading its unsequenced columns as
    gaps made hlagenie-match report 70 mismatches.
    """

    mismatches = sum(
        genie.isPositionMismatched("C*01:11", "C*01:02", position)
        for position in range(1, 275)
    )

    assert mismatches == 1


def test_isUnknown_separates_unsequenced_from_deleted(genie):
    # C*01:11 has no sequence at mature position 1
    assert genie.isUnknown("C*01:11", 1)
    # C*01:02 does
    assert not genie.isUnknown("C*01:02", 1)


def test_isUnknown_rejects_an_allele_not_in_the_database(genie):
    with pytest.raises(KeyError):
        genie.isUnknown("A*99:99", 1)


def test_a_deletion_does_not_make_an_allele_incomplete(genie):
    """DQA1*02:01 is fully sequenced; it just has a one-residue deletion"""

    assert "DQA1*02:01" not in genie.listIncompletes("DQA1")
    assert "DQA1*02:01" in genie.listCompletes("DQA1")


def test_an_unsequenced_position_is_not_counted_against_a_donor(genie):
    """A position neither side has sequenced cannot be a mismatch"""

    assert (
        genie.countAAMismatchesAllele("C*01:11", "C*01:11", "C*01:02", "C*01:02", 1)
        == 0
    )


def test_state_strings_line_up_with_sequences(genie):
    mismatched = [a for a in genie.seqs if len(genie.states[a]) != len(genie.seqs[a])]

    assert mismatched == []


def test_imputation_changes_no_known_residue():
    """Imputation fills only what IPD-IMGT/HLA has not sequenced"""

    plain = hlagenie.init("3660")
    filled = hlagenie.init("3660", imputed=True, imputation_method="segment_knn")

    # no two-field name is lost
    assert set(plain.seqs) == set(filled.seqs)

    imputed_columns = 0
    for allele, sequence in plain.seqs.items():
        assert len(filled.seqs[allele]) == len(sequence)
        for i, state in enumerate(plain.states[allele]):
            if state == ".":
                assert filled.seqs[allele][i] == sequence[i]
            elif state == "*" and has_expression_suffix(allele):
                # suffixed alleles are left unsequenced
                assert filled.states[allele][i] == "*"
            elif state == "*":
                assert filled.states[allele][i] == STATE_IMPUTED
                imputed_columns += 1

    assert imputed_columns > 0
    # an imputed residue is still not an observation
    assert filled.isUnknown("C*01:11", 1)
