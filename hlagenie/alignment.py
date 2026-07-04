"""Parse IMGT/HLA protein *text* alignments (``*_prot.txt``).

Unlike the MSF alignments (which HLAgenie uses for sequences), the text
alignments distinguish the cases that matter for re-referencing:

    * a residue letter (or ``-`` meaning "identical to the reference")
    * ``.``  -- a true indel/deletion (the allele has no residue at this column)
    * ``X``  -- an unknown residue (sequenced but ambiguous)
    * an unsequenced region -- the allele's line simply ends early; parsed here
      as the :data:`UNSEQUENCED` sentinel

This is the data source that lets HLAgenie tell a genuine deletion apart from a
region that was never sequenced.
"""

import sys

import requests
from urllib.error import URLError

from .load import IMGT_HLA_URL

# Sentinel for positions an allele does not reach (unsequenced regions). Chosen
# because it never appears as a residue in the IMGT protein alignments.
UNSEQUENCED = "*"


def parse_prot_alignment(text: str):
    """Parse an IMGT ``*_prot.txt`` alignment into per-allele column strings.

    :param text: full text of a ``*_prot.txt`` alignment file
    :return: ``(reference_id, {allele_id: aligned_string})`` where every string
        has the same length (the alignment width). Each character is a residue
        (``-`` resolved to the reference residue), ``.`` for a deletion, ``X``
        for an unknown residue, or :data:`UNSEQUENCED` for an unsequenced column.
    """
    lines = text.split("\n")
    block_starts = [i for i, line in enumerate(lines) if line.startswith(" Prot")]
    block_starts.append(len(lines))

    columns = {}  # allele_id -> list of characters
    order = []
    for b in range(len(block_starts) - 1):
        start, end = block_starts[b], block_starts[b + 1]
        # A block is a "Prot" marker line, a tick line, then allele rows.
        rows = []
        for line in lines[start + 2 : end]:
            if not line.strip():
                continue
            parts = line.split(None, 1)
            name = parts[0]
            chars = parts[1].replace(" ", "") if len(parts) > 1 else ""
            rows.append((name, chars))
        if not rows:
            continue

        width = len(rows[0][1])  # the reference row defines the block width
        present = set()
        for name, chars in rows:
            present.add(name)
            if name not in columns:
                columns[name] = []
                order.append(name)
            # a short row means the trailing columns were not sequenced
            columns[name].extend(chars + UNSEQUENCED * (width - len(chars)))
        # alleles missing from this block are unsequenced across its width
        for name in order:
            if name not in present:
                columns[name].extend(UNSEQUENCED * width)

    if not order:
        raise ValueError("no alignment blocks found in protein alignment text")

    reference_id = order[0]
    reference = columns[reference_id]
    # resolve '-' (identical to reference) to the reference's residue
    resolved = {
        name: "".join(
            reference[i] if char == "-" else char for i, char in enumerate(chars)
        )
        for name, chars in columns.items()
    }
    return reference_id, resolved


def _download_alignment(imgt_version: str, name: str):
    """Fetch a ``<name>_prot.txt`` alignment, or ``None`` if it does not exist."""
    url = f"{IMGT_HLA_URL}/{imgt_version}/alignments/{name}_prot.txt"
    try:
        response = requests.get(url, timeout=15)
    except URLError as e:
        print(f"Error downloading {url}", e, file=sys.stderr)
        sys.exit(1)
    if response.status_code != 200:
        return None
    return response.text


def load_protein_alignment(imgt_version: str, locus: str):
    """Download and parse the ``*_prot.txt`` alignment for a locus.

    Recent IMGT/HLA releases give every classical locus (including DRB3/DRB4/
    DRB5 individually) its own text alignment file. Older releases instead ship
    a single combined ``DRB_prot.txt`` for all DRB loci; when the per-locus file
    is absent we fall back to that combined alignment (each call site filters to
    the locus it needs).

    :param imgt_version: IMGT/HLA database version
    :param locus: HLA locus
    :return: ``(reference_id, {allele_id: aligned_string})`` (see
        :func:`parse_prot_alignment`)
    :raises FileNotFoundError: if no protein alignment is available
    """
    text = _download_alignment(imgt_version, locus)
    if text is None and locus.startswith("DRB"):
        text = _download_alignment(imgt_version, "DRB")
    if text is None:
        raise FileNotFoundError(
            f"No protein alignment for locus {locus!r} at IMGT/HLA "
            f"version {imgt_version}"
        )
    return parse_prot_alignment(text)
