"""Offline tests for indel handling. All sequences are synthetic."""

import csv
import sqlite3

import pytest

from hlagenie import data_repository as dr
from hlagenie import db, indels
from hlagenie.genie import GENIE

# columns   01 2345678901 2345
# leader MK, mature A1 C2 [gap gap gap] D3 E4 F5 G6 G7 H8, then the extension
REF = "MKAC---DEFGGH--"
REF_STATES = "............." + "XX"


@pytest.fixture
def frame():
    return indels.ReferenceFrame("X", REF, 2)


def find(frame, sequence, states=REF_STATES):
    return indels.find_indels(frame, sequence, states)


def compare(frame, one, two):
    return indels.compare(frame, "X*01:01", "a", one, "b", two)


def test_reference_has_no_indels(frame):
    assert frame.positions == [-2, -1, 1, 2, 3, 4, 5, 6, 7, 8]
    assert find(frame, REF) == []


@pytest.mark.parametrize(
    ("sequence", "states", "label", "case"),
    [
        ("MKACWYVDEFGGH--", REF_STATES, "X:2_3insWYV", "insertion"),
        ("MKACW--DEFGGH--", REF_STATES, "X:2_3insW", "part of the run used"),
        ("MKAC---D-FGGH--", REF_STATES, "X:E4del", "one residue deleted"),
        ("MKAC-----FGGH--", REF_STATES, "X:3_4del", "two residues deleted"),
        ("MKA-----EFGGH--", REF_STATES, "X:2_3del", "deletion over a gap run"),
        ("M--C---DEFGGH--", REF_STATES, "X:-1_1del", "no position 0"),
        ("MKAC---DEFGGHAC", "." * 15, "X:8extAC", "C-terminal extension"),
        ("MKACWY-DEFGGH--", "......*......XX", "X:2_3insWYX", "partly sequenced"),
    ],
)
def test_labels(frame, sequence, states, label, case):
    assert [e.label for e in find(frame, sequence, states)] == [label], case


def test_partly_sequenced_insertion_is_flagged(frame):
    (event,) = find(frame, "MKACWY-DEFGGH--", "......*......XX")
    assert event.complete is False
    (event,) = find(frame, "MKACWYVDEFGGH--")
    assert event.complete is True


def test_unsequenced_and_ended_are_not_deletions(frame):
    assert find(frame, "MKAC---D-----" + "--", "........*****XX") == []
    assert find(frame, "MKAC---D-----" + "--", "........XXXXXXX") == []


def test_insertion_next_to_deletion_stays_two_events(frame):
    labels = [e.label for e in find(frame, "MKACW---EFGGH--")]
    assert labels == ["X:2_3insW", "X:D3del"]


def test_insertion_inside_a_deletion_splits_it(frame):
    labels = [e.label for e in find(frame, "MKA-W---EFGGH--")]
    assert labels == ["X:C2del", "X:2_3insW", "X:D3del"]


def test_equivalent_placements_of_a_deletion(frame):
    (event,) = find(frame, "MKAC---DEF-GH--")
    assert event.label == "X:G6del"
    assert (event.equivalent_first, event.equivalent_last) == ("X:G6del", "X:G7del")


def test_equivalent_placements_of_an_insertion(frame):
    # A C [AC] D is the same protein as [AC] A C D
    (event,) = find(frame, "MKACAC-DEFGGH--")
    assert event.label == "X:2_3insAC"
    assert event.equivalent_first == "X:-1_1insAC"
    assert event.equivalent_last == "X:2_3insAC"


def test_every_equivalent_label_gives_the_same_protein(frame):
    plain = REF.replace("-", "")
    assert plain[:2] + "AC" + plain[2:] == plain[:4] + "AC" + plain[4:]


def test_wrong_width_raises(frame):
    with pytest.raises(ValueError, match="columns"):
        find(frame, "MKAC")


def test_substitutions_after_an_insertion_keep_their_number(frame):
    result = compare(frame, (REF, REF_STATES), ("MKACWYVDEFGGY--", REF_STATES))
    assert [s.label for s in result.substitutions] == ["H8Y"]
    (indel,) = result.indels
    assert (indel.start, indel.end) == (2, 3)
    assert (indel.allele1, indel.allele2) == ("=", "X:2_3insWYV")
    assert result.undetermined_indels == []


def test_a_deletion_is_never_a_substitution(frame):
    result = compare(frame, (REF, REF_STATES), ("MKAC-----FGGH--", REF_STATES))
    assert result.substitutions == []
    assert [(i.allele1, i.allele2) for i in result.indels] == [("=", "X:3_4del")]


def test_shared_indel_is_not_a_difference(frame):
    allele = ("MKACWYVD-FGGH--", REF_STATES)
    result = compare(frame, allele, allele)
    assert result.indels == result.undetermined_indels == []


def test_two_insertions_of_different_length_are_one_difference(frame):
    result = compare(
        frame, ("MKACW--DEFGGH--", REF_STATES), ("MKACWYVDEFGGH--", REF_STATES)
    )
    assert [(i.allele1, i.allele2) for i in result.indels] == [
        ("X:2_3insW", "X:2_3insWYV")
    ]


def test_alignment_inside_an_insertion_does_not_matter(frame):
    result = compare(
        frame, ("MKACW--DEFGGH--", REF_STATES), ("MKAC--WDEFGGH--", REF_STATES)
    )
    assert result.indels == result.undetermined_indels == []


def test_overlapping_deletions_are_one_difference(frame):
    result = compare(
        frame, ("MKAC---D-FGGH--", REF_STATES), ("MKAC-----FGGH--", REF_STATES)
    )
    (indel,) = result.indels
    assert (indel.start, indel.end) == (3, 4)
    assert (indel.allele1, indel.allele2) == ("X:E4del", "X:3_4del")


def test_unsequenced_site_is_undetermined_not_a_match(frame):
    unsequenced = ("MKAC----EFGGH--", "....****.....XX")
    for other, text in ((REF, "="), ("MKACWYVDEFGGH--", "X:2_3insWYV")):
        result = compare(frame, unsequenced, (other, REF_STATES))
        assert result.indels == []
        assert [(i.allele1, i.allele2) for i in result.undetermined_indels] == [
            ("?", text)
        ]
        assert result.unsequenced1 == [(3, 3)]
        assert result.unsequenced2 == []


def test_partly_sequenced_insertion(frame):
    partial = ("MKACWY-DEFGGH--", "......*......XX")
    # it agrees with the full insertion as far as it goes
    result = compare(frame, partial, ("MKACWYVDEFGGH--", REF_STATES))
    assert result.indels == []
    assert len(result.undetermined_indels) == 1
    # but it cannot be the reference form
    result = compare(frame, partial, (REF, REF_STATES))
    assert len(result.indels) == 1
    assert result.undetermined_indels == []


def test_protein_that_ended_early(frame):
    ended = ("MKA------------", "...XXXXXXXXXXXX")
    result = compare(frame, ended, ("MKACWYVDEFGGH--", REF_STATES))
    assert result.ends1 == 2
    assert result.ends2 is None
    assert result.substitutions == result.indels == []
    assert [i.allele1 for i in result.undetermined_indels] == ["ended"]


def test_extension(frame):
    extended = ("MKAC---DEFGGHAC", "." * 15)
    result = compare(frame, (REF, REF_STATES), extended)
    assert [(i.allele1, i.allele2) for i in result.indels] == [("=", "X:8extAC")]


def test_extension_beside_an_unsequenced_end_is_undetermined(frame):
    extended = ("MKAC---DEFGGHAC", "." * 15)
    unsequenced = ("MKAC---DEFG----", "...........**XX")
    result = compare(frame, unsequenced, extended)
    assert result.indels == []
    assert [(i.allele1, i.allele2) for i in result.undetermined_indels] == [
        ("?", "X:8extAC")
    ]


@pytest.fixture
def genie(monkeypatch):
    # build the object without downloading anything
    monkeypatch.setitem(dr.config, "loci", ["X"])
    monkeypatch.setitem(dr.config, "refseq", {"X": "X*01:01"})
    monkeypatch.setitem(dr.config, "first_ten", {"X*01:01": "ACDEFGGHIL"})
    reference = "MKAC---DEFGGHIL"
    seqs = {
        "X*01:01:01:01": reference,
        "X*01:01:01:02": "MKACWYVDEFGGHIL",
        "X*02:01:01N": "MKAC---D-FGGHIL",
        "X*02:01:02": "MKAC---DEFGGHIV",
        "X*03:01N": "MKAC---D-FGGHIL",
    }
    monkeypatch.setattr(
        dr,
        "load_alignment_txt",
        lambda *_: (seqs, {name: "." * 15 for name in seqs}),
    )
    monkeypatch.setattr(dr, "_alignments", {})
    g = object.__new__(GENIE)
    g.imgt_version = "0000"
    g.imputed = False
    g.imputation_method = "nearest"
    g.db_connection = sqlite3.connect(":memory:")
    return g


def test_two_field_name_means_the_first_named_allele(genie):
    result = genie.compareAlleles("X*01:01", "X*02:01")
    assert (result.record1, result.record2) == ("X*01:01:01:01", "X*02:01:02")
    assert [s.label for s in result.substitutions] == ["L10V"]
    assert result.reference == "X*01:01:01:01"


def test_full_names_are_compared_exactly(genie):
    result = genie.compareAlleles("X*01:01:01:01", "X*01:01:01:02")
    assert [i.allele2 for i in result.indels] == ["X:2_3insWYV"]


def test_suffix_is_never_ignored(genie):
    assert genie.compareAlleles("X*02:01N", "X*01:01").record1 == "X*02:01:01N"
    with pytest.raises(KeyError, match="X\\*03:01 is not in the alignment"):
        genie.compareAlleles("X*03:01", "X*01:01")


def test_bad_names_raise(genie):
    with pytest.raises(ValueError, match="same locus"):
        genie.compareAlleles("X*01:01", "Y*01:01")
    with pytest.raises(ValueError, match="not one of"):
        genie.listIndels("Y")
    with pytest.raises(KeyError):
        genie.compareAlleles("X*01:01", "X*99:99")


def test_record_tables_keep_file_order(genie):
    args = (genie.db_connection, "0000", "X", False, "nearest")
    first = dr.generate_record_tables(*args)
    assert db.table_exists(genie.db_connection, "X_record")
    again = dr.generate_record_tables(*args)
    assert [list(d.items()) for d in first] == [list(d.items()) for d in again]


def test_list_indels_and_csv(genie, tmp_path):
    path = tmp_path / "indels.csv"
    rows = genie.listIndels("X", path)
    assert [(r.label, r.n_records, r.suffixed_only) for r in rows] == [
        ("X:2_3insWYV", 1, False),
        ("X:E4del", 2, True),
    ]
    with open(path, encoding="utf-8", newline="") as handle:
        written = list(csv.DictReader(handle))
    assert [w["label"] for w in written] == [r.label for r in rows]
    assert written[1]["records"] == "X*02:01:01N X*03:01N"
    assert written[0]["reference"] == "X*01:01:01:01"
    assert written[0]["imgt_version"] == "0000"


def test_inferred_differences_are_marked(frame):
    inferred = ("MKACWYV--FGGY--", "....iiiii...iXX")
    result = compare(frame, (REF, REF_STATES), inferred)
    assert [(s.label, s.imputed) for s in result.substitutions] == [("H8Y", True)]
    (indel,) = result.indels
    assert indel.allele2 == "X:2_3insWYV;X:3_4del"
    assert indel.imputed is True
    assert [e.imputed for e in indel.events2] == [True, True]
    assert result.undetermined_indels == result.unsequenced2 == []
    assert result.imputed1 == []
    assert result.imputed2 == [(3, 4), (8, 8)]


def test_a_difference_is_marked_when_the_reference_form_is_inferred(frame):
    result = compare(
        frame,
        (REF, "....iii......XX"),
        ("MKACWYVDEFGGH--", REF_STATES),
    )
    assert [(i.allele1, i.imputed) for i in result.indels] == [("=", True)]


def test_inferred_and_sequenced_carriers_share_a_row(frame):
    seqs = {"X*01:02": "MKACWYVDEFGGH--", "X*01:03": "MKACWYVDEFGGH--"}
    states = {"X*01:02": REF_STATES, "X*01:03": "....iii......XX"}
    (row,) = indels.summarize(frame, "X*01:01", "0000", seqs, states)
    assert (row.n_records, row.n_records_imputed) == (2, 1)


def test_imputed_records_are_computed_once(genie, monkeypatch):
    calls = []

    def fake(seqs, states, method):
        calls.append(method)
        return seqs, states, dict.fromkeys(seqs, "")

    monkeypatch.setattr(dr.impute_module, "impute_locus", fake)
    genie.imputed, genie.imputation_method = True, "segment_knn"
    first = genie.compareAlleles("X*01:01", "X*02:01")
    # a new process: nothing in memory, only the database
    genie.__dict__.pop("_record_cache")
    dr._alignments.clear()
    monkeypatch.setattr(dr, "load_alignment_txt", None)
    assert genie.compareAlleles("X*01:01", "X*02:01") == first
    assert calls == ["segment_knn"]
