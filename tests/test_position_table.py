"""Tests for the per-position amino-acid table feature.

positionTable returns a pandas DataFrame (rows = alleles, columns = mature
positions); writePositionTable writes the same content to CSV/TSV without
requiring pandas.
"""

import csv
import sys

import pytest

pytestmark = pytest.mark.network


class TestPositionTable:
    def test_default_columns_span_reference(self, genie):
        df = genie.positionTable("A")
        assert df.shape[1] == genie.positionRange("A").max_position  # 341
        assert list(df.columns[:3]) == [1, 2, 3]
        assert df.shape[0] == sum(1 for a in genie.seqs if a.startswith("A*"))

    def test_cells_match_getAA(self, genie):
        positions = [9, 44, 45, 116, 156]
        df = genie.positionTable("A", positions=positions)
        for allele in ["A*01:01", "A*02:01", "A*03:01"]:
            for p in positions:
                assert df.loc[allele, p] == genie.getAA(allele, p)

    def test_subset_positions_preserve_order(self, genie):
        df = genie.positionTable("B", positions=[45, 44])
        assert list(df.columns) == [45, 44]

    def test_single_int_position(self, genie):
        df = genie.positionTable("C", positions=45)
        assert list(df.columns) == [45]

    def test_natural_allele_order(self, genie):
        alleles = list(genie.positionTable("A", positions=[1]).index)
        assert (
            alleles.index("A*01:01")
            < alleles.index("A*02:01")
            < alleles.index("A*11:01")
        )

    def test_gap_fill_beyond_length(self, genie):
        df = genie.positionTable("A", positions=[9999])
        assert set(df[9999].unique()) == {"-"}

    def test_custom_gap_value(self, genie):
        df = genie.positionTable("A", positions=[9999], gap=".")
        assert set(df[9999].unique()) == {"."}

    def test_unknown_locus_raises(self, genie):
        with pytest.raises(ValueError):
            genie.positionTable("NOPE")


class TestWritePositionTable:
    def test_csv_header_and_values(self, genie, tmp_path):
        path = genie.writePositionTable("A", tmp_path / "a.csv", positions=[44, 45])
        with open(path) as handle:
            rows = list(csv.reader(handle))
        assert rows[0] == ["allele", "44", "45"]
        allele = rows[1][0]
        assert rows[1][1] == genie.getAA(allele, 44)
        assert rows[1][2] == genie.getAA(allele, 45)
        assert len(rows) - 1 == sum(1 for a in genie.seqs if a.startswith("A*"))

    def test_tsv_delimiter(self, genie, tmp_path):
        path = genie.writePositionTable(
            "A", tmp_path / "a.tsv", positions=[44], delimiter="\t"
        )
        assert "\t" in open(path).readline()


class TestPandasOptional:
    def test_positiontable_without_pandas_raises(self, genie, monkeypatch):
        # Simulate pandas being unavailable.
        monkeypatch.setitem(sys.modules, "pandas", None)
        with pytest.raises(ImportError, match="pandas"):
            genie.positionTable("A", positions=[1])

    def test_write_works_without_pandas(self, genie, tmp_path, monkeypatch):
        monkeypatch.setitem(sys.modules, "pandas", None)
        path = genie.writePositionTable("A", tmp_path / "a.csv", positions=[1])
        assert path is not None
