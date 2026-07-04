"""Assign HLA serological specificities (HATS) from a protein sequence.

This ports the assignment logic of HATS (HLA Allele To Serotype,
https://github.com/kosoegawa/HATS, Osoegawa et al.). Each serological antigen is
defined by the residues at a set of Determining Epitope Positions (DEPs); an
allele is assigned by comparing its residues at those positions to the antigen
definitions, which are shipped in ``hlagenie/data/serotype/<locus>.json`` and
regenerated from HATS per IMGT/HLA release.

Qualifier meanings (from HATS):
    * ``F`` (FULL)       -- residues match an antigen at every DEP
    * ``S`` (SEROTYPE)   -- residues match the critical ``LAX`` residues
    * ``I`` (INCOMPLETE) -- a single mismatch among the ``LAX`` residues,
                            reported as ``Antigen_position``
    * ``U`` (UNASSIGNED) -- no match

Degeneracy is already encoded in the definitions as slash-separated residues
(e.g. ``Y/F``); a residue matches a target if it appears in ``target.split("/")``.
"""

import json
import os
from collections import namedtuple

# A serological assignment for an allele.
Serotype = namedtuple(
    "Serotype",
    ["antigen", "qualifier", "broad", "split", "associated", "mismatch"],
)

UNASSIGNED = Serotype(None, "U", "", "", "", None)

_DATA_DIR = os.path.join(os.path.dirname(__file__), "data", "serotype")
_definitions_cache = {}


def load_definitions(locus):
    """Load (and cache) the antigen definitions for a locus."""
    if locus not in _definitions_cache:
        path = os.path.join(_DATA_DIR, f"{locus}.json")
        with open(path) as handle:
            _definitions_cache[locus] = json.load(handle)
    return _definitions_cache[locus]


def _matches(residue, target):
    """Whether a residue matches a (possibly degenerate) target residue."""
    return residue is not None and residue in target.split("/")


def _all_match(residues, definition):
    return all(_matches(residues.get(int(p)), aa) for p, aa in definition.items())


def assign(locus, residues):
    """Assign the serological specificity for an allele's residues.

    :param locus: HLA locus (e.g. ``"A"``)
    :param residues: ``{position: residue}`` in HATS numbering (a position that
        was not sequenced may be absent or ``None``)
    :return: a :class:`Serotype`
    """
    antigens = load_definitions(locus)["antigens"]

    # FULL: matches an antigen at every DEP
    for antigen, info in antigens.items():
        if _all_match(residues, info["dep"]):
            return Serotype(
                antigen, "F", info["broad"], info["split"], info["associated"], None
            )

    # SEROTYPE: matches the critical LAX residues
    for antigen, info in antigens.items():
        if info["lax"] and _all_match(residues, info["lax"]):
            return Serotype(
                antigen, "S", info["broad"], info["split"], info["associated"], None
            )

    # INCOMPLETE: a single mismatch among the LAX residues
    for antigen, info in antigens.items():
        mismatched = [
            int(p) for p, aa in info["lax"].items() if not _matches(residues.get(int(p)), aa)
        ]
        if len(mismatched) == 1:
            return Serotype(
                antigen,
                "I",
                info["broad"],
                info["split"],
                info["associated"],
                f"{antigen}_{mismatched[0]}",
            )

    return UNASSIGNED
