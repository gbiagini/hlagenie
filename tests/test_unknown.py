"""Tests that an unsequenced residue is not treated as a gap.

These build a cache for release 3.66.0, so they need the network.
"""

import sqlite3
from contextlib import closing

import pytest

import hlagenie
from hlagenie import data_repository as dr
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


def test_observed_leader_substitution(genie):
    donor, recipient = "DQB1*05:263", "DQB1*05:01"
    assert not genie.isUnknown(donor, -1)
    assert genie.isPositionMismatched(donor, recipient, -1)
    assert genie.countAAMismatchesAllele(donor, donor, recipient, recipient, -1) == 1


@pytest.fixture(scope="module")
def gapped():
    return hlagenie.init("3660", ungap=False)


def test_two_insertions_do_not_add_a_substitution(gapped):
    one, two = "C*17:42", "C*17:43"
    # The CLI iterates over these same mature alignment columns.
    positions = range(1, len(gapped.seqs[one]) + 1)
    assert sum(gapped.isPositionMismatched(one, two, p) for p in positions) == 2
    assert (
        sum(gapped.countAAMismatchesAllele(one, one, two, two, p) for p in positions)
        == 2
    )
    assert gapped.getAA(one, 339) != gapped.getAA(two, 339)
    assert not gapped.isPositionMismatched(one, two, 339)
    assert not gapped.isPositionMismatched(one, "C*01:02", 339)


def test_coverage_includes_leader(genie):
    assert "A*02:374" in genie.listIncompletes("A")
    assert "A*02:374" not in genie.listCompletes("A")


@pytest.mark.parametrize("gapped_first", [False, True])
@pytest.mark.parametrize("seqtype", ["prot", "nuc"])
def test_classifications_independent_of_cache_order(
    genie, gapped, monkeypatch, gapped_first, seqtype
):
    first, second = (gapped, genie) if gapped_first else (genie, gapped)

    def classifications(instance, connection):
        monkeypatch.setattr(instance, "db_connection", connection)
        return (
            set(instance.listCompletes("C", seqtype)),
            set(instance.listIncompletes("C", seqtype)),
            set(instance.listExtendeds("C", seqtype)),
        )

    with closing(sqlite3.connect(":memory:")) as shared:
        results = classifications(first, shared)
        assert classifications(second, shared) == results
    with closing(sqlite3.connect(":memory:")) as fresh:
        assert classifications(second, fresh) == results

    complete, incomplete, extended = results
    assert complete and incomplete and complete.isdisjoint(incomplete)
    assert not any(a == "C*17:01" or a.startswith("C*17:01:") for a in extended)
    if seqtype == "prot":
        assert "C*01:02" in complete
        assert "C*01:11" in incomplete
        assert extended


@pytest.mark.parametrize("family", ["gapped", "ungapped", "gapped_nuc", "ungapped_nuc"])
def test_partial_alignment_cache_is_rebuilt(family):
    with closing(sqlite3.connect(":memory:")) as conn:
        for suffix in ("", "_state", "_conf"):
            for name in dr.config[f"{family}_tables"]:
                conn.execute(f"CREATE TABLE {name}{suffix} (allele TEXT)")
            assert dr._alignment_cached(conn, family, False) == (suffix != "")
            assert dr._alignment_cached(conn, family, True) == (suffix == "_conf")


def test_insertion_site_not_sequenced_is_undetermined(genie):
    """DQB1*06:01:02 is unsequenced on both sides of the exon 5 site"""
    result = genie.compareAlleles("DQB1*06:01:01:01", "DQB1*06:01:02")

    assert result.indels == []
    assert ("DQB1:226_227insPQGPPPAG", "?") in [
        (i.allele1, i.allele2) for i in result.undetermined_indels
    ]
    # sequenced on both sides, so the absence is known
    known = genie.compareAlleles("DQB1*05:03:01:01", "DQB1*05:03:01:03")
    assert [(i.allele1, i.allele2) for i in known.indels] == [
        ("DQB1:226_227insPQGPPPAG", "=")
    ]
