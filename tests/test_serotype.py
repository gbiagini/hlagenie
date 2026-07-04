"""Tests for HATS serological assignment (genie.serotype).

The matcher and shipped definitions are exercised offline; a few well-known
allele assignments are checked end to end (network).
"""

import pytest

from hlagenie import serotype


def _sequence_for(info):
    """Build a mature sequence carrying an antigen's reference DEP residues."""
    residues = {int(p): aa for p, aa in info["dep"].items()}
    chars = ["A"] * max(residues)
    for position, residue in residues.items():
        chars[position - 1] = residue
    return "".join(chars)


class TestMatcher:
    """Pure matcher against the shipped antigen definitions (no network)."""

    def test_definitions_ship_for_all_serotype_loci(self):
        for locus in ("A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1",
                      "DRB1", "DRB3", "DRB4", "DRB5"):
            defs = serotype.load_definitions(locus)
            assert defs["antigens"] and defs["positions"]

    def test_full_assignment(self):
        # An antigen's own reference residues assign as FULL.
        defs = serotype.load_definitions("A")
        result = serotype.assign("A", _sequence_for(defs["antigens"]["A1"]))
        assert result.qualifier == "F"
        assert result.broad == "A1"

    def test_unassigned_when_no_match(self):
        # 'X' never equals a specific target residue, so nothing matches.
        result = serotype.assign("A", "X" * 400)
        assert result.qualifier == "U"
        assert result.antigen is None

    def test_insilico_is_curated(self):
        result = serotype.insilico("DQB1*06:06")
        assert result.qualifier == "InSilico"
        assert result.broad == "DQ1"
        assert serotype.insilico("A*01:01") is None


@pytest.mark.network
class TestGenieSerotype:
    def test_known_assignments(self, genie):
        assert genie.serotype("A*01:01").broad == "A1"
        assert genie.serotype("A*01:01").qualifier == "F"
        assert genie.serotype("A*02:01").antigen == "A0201"
        assert genie.serotype("B*07:02").broad == "B7"
        assert genie.serotype("C*01:02").antigen.startswith("Cw")

    def test_reduces_higher_resolution(self, genie):
        assert genie.serotype("A*01:01:01:01").broad == "A1"

    def test_incomplete_reports_mismatch(self, genie):
        result = genie.serotype("DPB1*250:01")
        assert result.qualifier == "I"
        assert result.mismatch and "_" in result.mismatch

    def test_insilico_allele(self, genie):
        assert genie.serotype("DQB1*06:06").qualifier == "InSilico"

    def test_returns_named_tuple_fields(self, genie):
        result = genie.serotype("A*02:01")
        assert result.qualifier in ("F", "S", "I", "U", "InSilico")
        assert hasattr(result, "broad") and hasattr(result, "mismatch")

    def test_locus_without_definitions_raises(self, genie):
        with pytest.raises(ValueError):
            genie.serotype("DRA*01:01")
