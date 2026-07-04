"""Assign HLA serological specificities (HATS) from a protein sequence.

This ports the assignment logic of HATS (HLA Allele To Serotype,
https://github.com/kosoegawa/HATS, Osoegawa et al.). Each serological antigen is
defined by the residues at a set of Determining Epitope Positions (DEPs); an
allele is assigned by comparing its mature-protein residues to the antigen
definitions, which are shipped in ``hlagenie/data/serotype/<locus>.json`` and
regenerated from HATS per IMGT/HLA release.

Qualifier meanings (from HATS):
    * ``F`` (FULL)       -- residues match an antigen at every DEP (STRASSIGN)
    * ``S`` (SEROTYPE)   -- residues match an antigen's critical ``lax`` residues
    * ``I`` (INCOMPLETE) -- matches an antigen's ``lax`` residues with a single
                            DEP removed (ASSIGN::SHORT), reported ``Antigen_pos``
    * ``U`` (UNASSIGNED) -- no match
    * ``InSilico``       -- assigned by curation for a few alleles too short to
                            type (COMBINE.pm)

Each antigen definition stores its reference allele's residues at the relevant
positions. HATS applies a handful of position-specific residue equivalences at
match time (``ASSIGN.pm``); these are reproduced here, including the
frame-affecting way its ``SHORT`` routine tests them against the unspliced
position array.
"""

import json
import os
import re
from collections import namedtuple

# A serological assignment for an allele.
Serotype = namedtuple(
    "Serotype",
    ["antigen", "qualifier", "broad", "split", "associated", "mismatch"],
)

UNASSIGNED = Serotype(None, "U", "", "", "", None)

_DATA_DIR = os.path.join(os.path.dirname(__file__), "data", "serotype")
_definitions_cache = {}

# Position-specific residue equivalences HATS applies while building a target
# (ASSIGN.pm). Each entry is (locus predicate, position, equivalent residues,
# excluded reference alleles): at that position, any residue in the set matches
# a target that is also in the set, unless the antigen's reference is excluded.
_DEGENERACIES = (
    (lambda loc: loc == "B", 67, frozenset("SC"), frozenset()),
    (lambda loc: loc == "B", 67, frozenset("YF"), frozenset()),
    (lambda loc: loc == "B", 167, frozenset("SG"), frozenset()),
    (lambda loc: loc.startswith("DRB"), 67, frozenset("IL"), frozenset()),
    (lambda loc: loc.startswith("DRB"), 71, frozenset("KR"), frozenset()),
    (lambda loc: loc.startswith("DPB"), 69, frozenset("KR"), frozenset()),
    (lambda loc: loc.startswith("DRB"), 47, frozenset("FY"),
     frozenset({"DRB1*03:01", "DRB1*03:02"})),
    (lambda loc: loc == "DQB1", 57, frozenset("DVSA"),
     frozenset({"DQB1*03:02", "DQB1*03:03"})),
    (lambda loc: loc == "DPB1", 84, frozenset("GV"), frozenset()),
)

# Alleles HATS assigns by curation because they are too short to type
# (COMBINE.pm InSilico); mapped to the antigen whose hierarchy they inherit.
_INSILICO = {"DQB1*06:06": "DQ6", "DRB1*04:20": "DR0403"}

# SHORT removals HATS explicitly discards (ASSIGN::SHORT hardcoded exclusions).
_SHORT_EXCLUSIONS = (re.compile(r"DR11\d*_58"), re.compile(r"^A265_144$"))


def load_definitions(locus):
    """Load (and cache) the antigen definitions for a locus."""
    if locus not in _definitions_cache:
        path = os.path.join(_DATA_DIR, f"{locus}.json")
        with open(path) as handle:
            _definitions_cache[locus] = json.load(handle)
    return _definitions_cache[locus]


def _expand(locus, position, options, ref):
    """Widen a target residue set with HATS's position-specific degeneracies."""
    options = set(options)
    for matches_locus, pos, equivalents, excluded in _DEGENERACIES:
        if (pos == position and ref not in excluded
                and matches_locus(locus) and (options & equivalents)):
            options |= equivalents
    return options


def _cell(locus, sequence, position, target, ref):
    """Whether the residue at 1-based ``position`` matches ``target``."""
    index = position - 1
    if not 0 <= index < len(sequence):
        return False
    return sequence[index] in _expand(locus, position, target.split("/"), ref)


def _all_match(locus, sequence, definition, ref):
    return all(
        _cell(locus, sequence, int(pos), residue, ref)
        for pos, residue in definition.items()
    )


def _short_pattern(locus, positions, residues, ref, removed_index):
    """Build HATS's SHORT regex for an antigen with one DEP position removed.

    Reproduces ``ASSIGN::SHORT``: the target is the reference residues at the
    kept positions joined by fixed-length gaps, with degeneracies applied. The
    B67/DQB1-57/DPB1-84 tests are evaluated against the *original* (unspliced)
    position at each index, which after a removal can fire off-position and, for
    DQB1-57, drop the residue entirely -- shifting the downstream frame exactly
    as HATS does.
    """
    kept = [p for i, p in enumerate(positions) if i != removed_index]
    pattern = []
    for index, position in enumerate(kept):
        # HATS tests the B67/DQB1-57/DPB1-84 degeneracies against the unspliced
        # position at this index, so after a removal they can fire off-position.
        original = positions[index]
        aa = residues[str(position)].split("/")[0]

        if locus == "B" and original == 67:
            segment = "[SC]" if aa in "SC" else "[YF]" if aa in "YF" else aa
        elif locus == "B" and position == 167 and aa in "SG":
            segment = "[SG]"
        elif locus.startswith("DRB") and position == 67 and aa in "IL":
            segment = "[IL]"
        elif ((locus.startswith("DRB") and position == 71)
              or (locus.startswith("DPB") and position == 69)) and aa in "KR":
            segment = "[KR]"
        elif (locus.startswith("DRB") and position == 47 and aa in "FY"
              and ref not in ("DRB1*03:01", "DRB1*03:02")):
            segment = "[FY]"
        elif (locus == "DQB1" and original == 57
              and ref not in ("DQB1*03:02", "DQB1*03:03")):
            # HATS appends [D,V,S,A] or, off-position, nothing (dropping it).
            segment = "[DVSA]" if aa in "DVSA" else ""
        elif locus == "DPB1" and original == 84 and aa in "GV":
            segment = "[GV]"
        else:
            segment = aa
        pattern.append(segment)

        if index != len(kept) - 1:
            pattern.append("[A-Z]{%d}" % (kept[index + 1] - position - 1))
    return "".join(pattern)


def _excluded_short(value):
    return any(pattern.search(value) for pattern in _SHORT_EXCLUSIONS)


# Serological locus prefix used in HATS's internal group keys.
_SERO_PREFIX = {
    "A": "A", "B": "B", "C": "Cw", "DQB1": "DQ", "DQA1": "DQA",
    "DRB1": "DR", "DRB3": "DR", "DRB4": "DR", "DRB5": "DR", "DPA1": "DPA",
}


def _group_key(locus, antigen, info):
    """HATS's internal group key for an antigen.

    This is the antigen's associated (four-digit) name when it has one; for a
    broad/split antigen it is the serological prefix plus the reference allele
    digits (``A*01:01`` -> ``A0101``, displayed as ``A1``). DPB1 uses HATS's own
    short codes, which are the shipped antigen keys. Selection of a
    cross-reactive INCOMPLETE compares these keys, not the display names.
    """
    if info["associated"]:
        return info["associated"]
    if locus == "DPB1":
        return antigen
    return _SERO_PREFIX.get(locus, locus) + info["ref"].split("*")[1].replace(":", "")


def _select_short(locus, allele, hits, antigens):
    """Choose one INCOMPLETE hit the way HATS does (COMBINE::COMBINED_TWO).

    ``hits`` is a list of ``(antigen, removed_position)``. With more than one hit
    (a "cross-reactive" INCOMPLETE), HATS prefers -- among the hits sorted by
    internal group key -- the first whose key matches the allele's own
    serological family; otherwise it takes the first.
    """
    keyed = sorted(
        (f"{_group_key(locus, antigen, antigens[antigen])}_{position}",
         antigen)
        for antigen, position in hits
    )
    chosen_antigen = keyed[0][1]
    chosen_position = keyed[0][0].rsplit("_", 1)[1]
    if len(keyed) > 1:
        locus, fields = allele.split("*")
        family = locus + fields.split(":")[0]
        family = (family.replace("DRB1", "DR")
                  .replace("C", "Cw").replace("DPB1", "DPB"))
        if "DPB" not in family:
            for entry, antigen in keyed:
                if re.search(family, entry.rsplit("_", 1)[0]):
                    chosen_antigen = antigen
                    chosen_position = entry.rsplit("_", 1)[1]
                    break
    return chosen_antigen, int(chosen_position)


def _record(antigen, info, qualifier, mismatch=None):
    return Serotype(
        antigen, qualifier, info["broad"], info["split"], info["associated"], mismatch
    )


def assign(locus, sequence, allele=""):
    """Assign the serological specificity for a mature protein sequence.

    :param locus: HLA locus (e.g. ``"A"``)
    :param sequence: the allele's mature protein sequence in HATS numbering
        (unsequenced positions represented by a non-residue placeholder)
    :param allele: the two-field allele name; used only to resolve which
        antigen an INCOMPLETE (cross-reactive) allele is reported against
    :return: a :class:`Serotype`
    """
    antigens = load_definitions(locus)["antigens"]

    # FULL (STRASSIGN): matches an antigen at every DEP.
    for antigen, info in antigens.items():
        if _all_match(locus, sequence, info["dep"], info["ref"]):
            return _record(antigen, info, "F")

    # SEROTYPE (ASSIGN): matches an antigen's critical (lax) residues.
    for antigen, info in antigens.items():
        if info["lax"] and _all_match(locus, sequence, info["lax"], info["ref"]):
            return _record(antigen, info, "S")

    # INCOMPLETE (SHORT): matches an antigen's lax residues with one DEP removed
    # (only antigens defined by more than four lax positions). HATS collects
    # every such hit, then reports one.
    hits = []
    for antigen, info in antigens.items():
        positions = sorted(int(p) for p in info["lax"])
        if len(positions) <= 4:
            continue
        for removed_index, removed in enumerate(positions):
            if _excluded_short(f"{antigen}_{removed}"):
                continue
            pattern = _short_pattern(
                locus, positions, info["lax"], info["ref"], removed_index
            )
            if re.search(pattern, sequence):
                hits.append((antigen, removed))
    if hits:
        antigen, removed = _select_short(
            locus, allele or f"{locus}*", hits, antigens
        )
        return _record(antigen, antigens[antigen], "I", f"{antigen}_{removed}")

    return UNASSIGNED


def insilico(allele):
    """Return the curated (InSilico) assignment for an allele, or ``None``.

    A few alleles are too short to type from sequence; HATS assigns them by
    curation (COMBINE.pm). ``allele`` should be two-field.
    """
    antigen = _INSILICO.get(allele)
    if antigen is None:
        return None
    locus = allele.split("*")[0]
    info = load_definitions(locus)["antigens"][antigen]
    return _record(antigen, info, "InSilico")
