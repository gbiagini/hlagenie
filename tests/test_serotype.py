"""Tests for HATS serological assignment (genie.serotype).

The matcher and shipped definitions are exercised offline; a few well-known
allele assignments are checked end to end (network).
"""

import pytest

from hlagenie import serotype


class TestMatcher:
    """Pure matcher against the shipped antigen definitions (no network)."""

    def test_definitions_ship_for_all_serotype_loci(self):
        for locus in ("A", "B", "C", "DPA1", "DPB1", "DQA1", "DQB1", "DRB1"):
            defs = serotype.load_definitions(locus)
            assert defs["antigens"] and defs["positions"]

    def test_full_assignment(self):
        # An antigen's own reference residues assign as FULL to that antigen.
        defs = serotype.load_definitions("A")
        a1 = defs["antigens"]["A1"]["dep"]
        residues = {int(p): aa.split("/")[0] for p, aa in a1.items()}
        result = serotype.assign("A", residues)
        assert result.antigen == "A1"
        assert result.qualifier == "F"
        assert result.broad == "A1"

    def test_unassigned_when_no_match(self):
        result = serotype.assign("A", {p: "Z" for p in range(1, 200)})
        assert result.qualifier == "U"
        assert result.antigen is None

    def test_incomplete_single_mismatch(self):
        # Take A1's LAX residues and break exactly one -> INCOMPLETE at that pos.
        defs = serotype.load_definitions("A")
        a1 = defs["antigens"]["A1"]
        residues = {int(p): aa.split("/")[0] for p, aa in a1["dep"].items()}
        broken = next(int(p) for p in a1["lax"])
        residues[broken] = "Z"
        result = serotype.assign("A", residues)
        assert result.qualifier == "I"
        assert result.mismatch and result.mismatch.endswith(f"_{broken}")


@pytest.mark.network
class TestGenieSerotype:
    def test_known_assignments(self, genie):
        assert genie.serotype("A*01:01").broad == "A1"
        assert genie.serotype("A*01:01").qualifier == "F"
        assert genie.serotype("A*02:01").antigen == "A0201"
        assert genie.serotype("B*07:02").broad == "B7"
        assert genie.serotype("C*01:02").antigen.startswith("C")

    def test_reduces_higher_resolution(self, genie):
        assert genie.serotype("A*01:01:01:01").broad == "A1"

    def test_returns_named_tuple_fields(self, genie):
        result = genie.serotype("A*02:01")
        assert result.qualifier in ("F", "S", "I", "U")
        assert hasattr(result, "broad") and hasattr(result, "mismatch")

    def test_locus_without_definitions_raises(self, genie):
        with pytest.raises(ValueError):
            genie.serotype("DRA*01:01")
