"""Tests for reference-based re-numbering.

referenceTable numbers positions by a user-chosen reference allele and, using
the IMGT text alignment, distinguishes a residue, a true deletion (``.``), and
an unsequenced position (``*``) -- a distinction the MSF-based getAA collapses
into ``-``.
"""

import csv
import sys

import pytest

from hlagenie import alignment


class TestParseAlignment:
    """The text-alignment parser is pure and needs no network."""

    def test_resolves_and_marks(self):
        text = (
            "# header\n"
            "\n"
            " Prot     1\n"
            "          |\n"
            " REF      ABC.DE\n"
            " V1       ---X--\n"
            " V2       L-.\n"
        )
        reference_id, parsed = alignment.parse_prot_alignment(text)
        assert reference_id == "REF"
        assert parsed["REF"] == "ABC.DE"          # reference kept as-is
        assert parsed["V1"] == "ABCXDE"           # '-' resolved to the reference
        assert parsed["V2"] == "LB.***"           # short row -> trailing unsequenced


@pytest.mark.network
class TestReferenceTable:
    def test_default_reference_matches_getAA(self, genie):
        # For complete alleles (no missing positions) the table equals getAA.
        positions = [1, 44, 45, 116, 156]
        df = genie.referenceTable("A", "A*01:01", positions=positions)
        for allele in ["A*01:01", "A*02:01", "A*03:01"]:
            assert list(df.loc[allele]) == [genie.getAA(allele, p) for p in positions]

    def test_refines_missing_positions(self, genie):
        # Where getAA returns the ambiguous '-', referenceTable gives the finer
        # unsequenced ('*') or deletion ('.') classification.
        partial = sorted(genie.listIncompletes("A"))[0]
        df = genie.referenceTable("A", "A*01:01")
        row = df.loc[partial]
        assert "*" in set(row)
        for position, value in row.items():
            if genie.getAA(partial, position) != "-":
                assert value == genie.getAA(partial, position)
            else:
                assert value in {"*", ".", "X"}

    def test_extended_reference_creates_deletions(self, genie):
        # An allele with an insertion, used as the reference, exposes a position
        # that is a deletion in an allele lacking that residue (here A*01:01).
        for extended in sorted(genie.listExtendeds("A")):
            df = genie.referenceTable("A", extended)
            if "." in set(df.loc["A*01:01"]):
                return  # deletion mechanism demonstrated
        pytest.fail("no extended allele produced a deletion against A*01:01")

    def test_unsequenced_not_labelled_deletion(self, genie):
        # A partial allele's flank is unsequenced, not a deletion.
        partial = sorted(genie.listIncompletes("A"))[0]
        row = genie.referenceTable("A", "A*01:01").loc[partial]
        assert list(row).count("*") > 0

    def test_custom_markers(self, genie):
        partial = sorted(genie.listIncompletes("A"))[0]
        row = genie.referenceTable(
            "A", "A*01:01", deletion="DEL", unsequenced="?"
        ).loc[partial]
        assert "?" in set(row)
        assert "*" not in set(row)

    def test_non_a_locus(self, genie):
        # DRB3 uses its own text alignment (not the DRB345 MSF); numbering still
        # matches getAA.
        positions = [1, 9, 26, 74]
        df = genie.referenceTable("DRB3", "DRB3*01:01", positions=positions)
        assert list(df.loc["DRB3*02:02"]) == [
            genie.getAA("DRB3*02:02", p) for p in positions
        ]

    def test_bad_reference_raises(self, genie):
        with pytest.raises(ValueError):
            genie.referenceTable("A", "B*07:02", positions=[1])  # wrong locus
        with pytest.raises(ValueError):
            genie.referenceTable("A", "A*99:99", positions=[1])  # nonexistent

    def test_out_of_range_position_raises(self, genie):
        with pytest.raises(ValueError):
            genie.referenceTable("A", "A*01:01", positions=[100000])


@pytest.mark.network
class TestWriteReferenceTable:
    def test_csv_header_and_values(self, genie, tmp_path):
        path = genie.writeReferenceTable(
            "A", "A*01:01", tmp_path / "a.csv", positions=[44, 45]
        )
        with open(path) as handle:
            rows = list(csv.reader(handle))
        assert rows[0] == ["allele", "44", "45"]

    def test_works_without_pandas(self, genie, tmp_path, monkeypatch):
        monkeypatch.setitem(sys.modules, "pandas", None)
        path = genie.writeReferenceTable(
            "A", "A*01:01", tmp_path / "a.csv", positions=[1]
        )
        assert path is not None


@pytest.mark.network
class TestPandasOptional:
    def test_referencetable_without_pandas_raises(self, genie, monkeypatch):
        monkeypatch.setitem(sys.modules, "pandas", None)
        with pytest.raises(ImportError, match="pandas"):
            genie.referenceTable("A", "A*01:01", positions=[1])
