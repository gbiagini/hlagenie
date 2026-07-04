"""Tests for Bw4/Bw6/Aw4/Aw6 and KIR C1/C2 assignment.

The classifier (hlagenie.kir) is pure and table-driven, so most cases are
covered offline; the network tests confirm the prototype alleles from the
feature request classify correctly end to end.
"""

import pytest

from hlagenie import kir


class TestCGroup:
    def test_c1(self):
        assert kir.c_group("V", "S", "N") == "C1"
        assert kir.c_group("V", "G", "N") == "C1"

    def test_c2(self):
        assert kir.c_group("V", "N", "K") == "C2"

    def test_uncertain(self):
        assert kir.c_group("V", "N", "N") == "Uncertain"
        assert kir.c_group("V", "S", "K") == "Uncertain"

    def test_none_when_not_valine_76(self):
        assert kir.c_group("E", "S", "N") is None


class TestAssign:
    # (locus, r76, r77, r80, r82, r83) -> expected, from Osoegawa et al. 2022 Table 1
    CASES = [
        ("B", "E", "N", "I", "L", "R", "Bw4"),
        ("B", "E", "S", "N", "R", "G", "Bw6"),
        ("A", "E", "N", "I", "L", "R", "Aw4"),   # Bw4 motif on A
        ("A", "V", "N", "K", "R", "G", "Aw6"),   # Bw6 motif on A even with 76=V
        ("B", "V", "S", "N", "R", "G", "C1"),    # Bw-negative B (B*46/B*73) -> C1
        ("B", "V", "G", "N", "R", "G", "C1"),
        ("C", "V", "S", "N", "R", "G", "C1"),
        ("C", "V", "N", "K", "R", "G", "C2"),
        ("C", "V", "N", "N", "R", "G", "Uncertain"),
        ("C", "V", "S", "K", "R", "G", "Uncertain"),
    ]

    @pytest.mark.parametrize("locus,r76,r77,r80,r82,r83,expected", CASES)
    def test_table(self, locus, r76, r77, r80, r82, r83, expected):
        assert kir.assign(locus, r76, r77, r80, r82, r83) == expected

    def test_bw_negative_b_without_c_motif(self):
        # A Bw-negative B allele that matches no C motif reports "Negative".
        assert kir.assign("B", "V", "A", "A", "R", "G") == "Negative"

    def test_non_class_i_raises(self):
        with pytest.raises(ValueError):
            kir.assign("DRB1", "E", "N", "I", "L", "R")


@pytest.mark.network
class TestKirLigand:
    # The prototype alleles from the feature request.
    PROTOTYPES = {
        "B*51:01": "Bw4",
        "B*07:36": "Bw4",
        "B*50:01": "Bw6",
        "B*41:01": "Bw6",
        "A*23:01": "Aw4",
    }

    @pytest.mark.parametrize("allele,expected", PROTOTYPES.items())
    def test_prototypes(self, genie, allele, expected):
        assert genie.kirLigand(allele) == expected

    def test_more_alleles(self, genie):
        assert genie.kirLigand("A*02:01") == "Aw6"
        assert genie.kirLigand("C*01:02") == "C1"
        assert genie.kirLigand("C*02:02") == "C2"
        assert genie.kirLigand("B*46:01") == "C1"   # Bw-negative B -> C1
        assert genie.kirLigand("B*73:01") == "C1"

    def test_reduces_higher_resolution(self, genie):
        assert genie.kirLigand("B*51:01:01:01") == "Bw4"

    def test_non_class_i_raises(self, genie):
        with pytest.raises(ValueError):
            genie.kirLigand("DRB1*01:01")

    def test_unsequenced_returns_unknown(self, genie, monkeypatch):
        # If a key residue is not sequenced (getAA returns '-'), the result is
        # "Unknown" rather than a wrong assignment.
        real_getAA = genie.getAA
        monkeypatch.setattr(
            genie, "getAA", lambda allele, p: "-" if p == 82 else real_getAA(allele, p)
        )
        assert genie.kirLigand("B*07:02") == "Unknown"
