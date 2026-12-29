import sys
import os
import re
import tempfile
import requests
from Bio import AlignIO
from urllib.error import URLError


def load_sequence_alignment(
    imgt_version: str, loc: str, imputed: bool, imputation_method: str
):
    """Retrieve sequence alignment from the IMGTHLA GitHub repository and store in a Named Temporary File until processed into the database

    :param imgt_version: The version of the IMGT/HLA database to use
    :param loc: The HLA locus to retrieve the sequence alignment for
    :return: Bio.Align.MultipleSeqAlignment object
    """
    # for DRB3, DRB4, and DRB5, use DRB345 alignment
    if loc in ["DRB3", "DRB4", "DRB5"]:
        loc = "DRB345"

    # if imputed is True, use the imputed sequence alignment
    if imputed:
        # GitHub URL for imputed sequences
        IMGT_HLA_URL = (
            "https://raw.githubusercontent.com/gbiagini/hla-imputed-sequences"
        )
        msf_p_url = (
            f"{IMGT_HLA_URL}/{imgt_version}/{imputation_method}/msf/{loc}_prot.msf"
        )
    else:
        # GitHub URL for IMGT/HLA
        IMGT_HLA_URL = "https://raw.githubusercontent.com/ANHIG/IMGTHLA"
        msf_p_url = f"{IMGT_HLA_URL}/{imgt_version}/msf/{loc}_prot.msf"

    try:
        # download the file data from the IMGT_HLA GitHub repository
        request = requests.get(msf_p_url, timeout=15)

        # create a Named Temporary File to store the file data
        tf = tempfile.NamedTemporaryFile(delete=False)

        # write the file data to the Named Temporary File
        tf.write(request.content)

        # read the data into a multiple sequence alignment object
        multi_seq = AlignIO.read(tf.name, "msf")

        # close the Named Temporary File, deleting it
        tf.close()
        os.unlink(tf.name)

    except URLError as e:
        print(f"Error downloading {msf_p_url}", e, file=sys.stderr)
        sys.exit(1)

    # return the multiple sequence alignment object
    return multi_seq


def load_nucleotide_alignment(
    imgt_version: str, loc: str, imputed: bool, imputation_method: str
):
    """Retrieve nucleotide alignment from the IMGTHLA GitHub repository and store in a Named Temporary File until processed into the database

    :param imgt_version: The version of the IMGT/HLA database to use
    :param loc: The HLA locus to retrieve the sequence alignment for
    :return: Bio.Align.MultipleSeqAlignment object
    """

    # for DRB3, DRB4, and DRB5, use DRB345 alignment
    if loc in ["DRB3", "DRB4", "DRB5"]:
        loc = "DRB345"

    # if imputed is True, use the imputed sequence alignment
    if imputed:
        # GitHub URL for imputed sequences
        IMGT_HLA_URL = (
            "https://raw.githubusercontent.com/gbiagini/hla-imputed-sequences"
        )
        msf_n_url = (
            f"{IMGT_HLA_URL}/{imgt_version}/{imputation_method}/msf/{loc}_nuc.msf"
        )
    else:
        # GitHub URL for IMGT/HLA
        IMGT_HLA_URL = "https://raw.githubusercontent.com/ANHIG/IMGTHLA"
        msf_n_url = f"{IMGT_HLA_URL}/{imgt_version}/msf/{loc}_nuc.msf"

    try:
        # download the file data from the IMGT_HLA GitHub repository
        request = requests.get(msf_n_url, timeout=15)

        # create a Named Temporary File to store the file data
        tf = tempfile.NamedTemporaryFile(delete=False)

        # write the file data to the Named Temporary File
        tf.write(request.content)

        # read the data into a multiple sequence alignment object
        multi_seq = AlignIO.read(tf.name, "msf")

        # close the Named Temporary File, deleting it
        tf.close()
        os.unlink(tf.name)

    except URLError as e:
        print(f"Error downloading {msf_n_url}", e, file=sys.stderr)
        sys.exit(1)

    # return the multiple sequence alignment object
    return multi_seq


# Base URL of the IPD-IMGT/HLA alignment files
IMGT_HLA_URL = "https://raw.githubusercontent.com/ANHIG/IMGTHLA"

# Loci that share one alignment file. DRB1, DRB3, DRB4 and DRB5 are all
# aligned to DRB1 in alignments/DRB_prot.txt and alignments/DRB_nuc.txt.
ALIGNMENT_FILE_LOCUS = {
    "DRB1": "DRB",
    "DRB3": "DRB",
    "DRB4": "DRB",
    "DRB5": "DRB",
}

# State codes that travel alongside a sequence, one character per column:
#   "." the column is known (a residue, or a true gap/deletion)
#   "*" the column was not sequenced
#   "X" the allele has no such position (truncated null, or past its end)
STATE_KNOWN = "."
STATE_UNKNOWN = "*"
STATE_ABSENT = "X"

# matches the allele name that starts a row of an alignment file
ALLELE_ROW = re.compile(r"^[A-Z0-9]+\*\d")

GAP_RUN = re.compile(r"\.+")


def _mark_unsequenced_gaps(row: str, reference: str) -> str:
    """Mark reference gap columns beside an unsequenced residue as unsequenced

    A gap where the reference has a residue is a deletion the file states
    outright, so it is left alone.
    """

    # "-" at a reference gap is a gap too
    chars = ["." if c == "-" and r == "." else c for c, r in zip(row, reference)]
    row = "".join(chars)
    for run in GAP_RUN.finditer(row):
        start, stop = run.span()
        if STATE_UNKNOWN in (row[start - 1 : start], row[stop : stop + 1]):
            for column in range(start, stop):
                if reference[column] == ".":
                    chars[column] = STATE_UNKNOWN
    return "".join(chars)


def parse_alignment_txt(lines, gap_char: str = "-"):
    """Parse an IPD-IMGT/HLA ``alignments/*.txt`` file.

    The text alignments, unlike the MSF alignments, distinguish a residue that
    was never sequenced ("*") from a true gap ("."). That distinction is what
    lets HLAGenie tell "unknown" from "deleted".

    The files print "." where the reference has a gap even if the row was not
    sequenced there, so a gap next to an unsequenced residue does not show that
    an insertion is missing. Those columns are returned as unsequenced.

    Rows are returned at a single width: the longest row in the file. A row
    that stops early does so because the protein (or CDS) ends there, which
    the file marks with "X"; those columns are padded with "X".

    This function does no I/O so that it can be tested offline.

    :param lines: the lines of the alignment file
    :param gap_char: character to use for a gap in the returned sequences
    :return: tuple of (sequences, states), both dicts keyed by allele name
    """

    # collect the raw rows in file order; an allele is spread over blocks
    chunks = {}
    order = []
    for line in lines:
        fields = line.split()
        if not fields or not ALLELE_ROW.match(fields[0]):
            continue
        allele = fields[0]
        if allele not in chunks:
            chunks[allele] = []
            order.append(allele)
        # "|" marks a feature boundary in the nucleotide alignments
        chunks[allele].append("".join(fields[1:]).replace("|", ""))

    if not order:
        raise ValueError("no allele rows found in alignment")

    rows = {allele: "".join(parts) for allele, parts in chunks.items()}

    # the first row of the file is the reference every other row is shown against
    width = max(len(row) for row in rows.values())
    reference = rows[order[0]].ljust(width, STATE_ABSENT)

    seqs = {}
    states = {}
    for allele in order:
        row = _mark_unsequenced_gaps(rows[allele].ljust(width, STATE_ABSENT), reference)

        sequence = []
        state = []
        for column, char in enumerate(row):
            # "-" means identical to the reference at this column
            if char == "-":
                char = reference[column]

            if char == STATE_UNKNOWN:
                sequence.append(gap_char)
                state.append(STATE_UNKNOWN)
            elif char == STATE_ABSENT:
                sequence.append(gap_char)
                state.append(STATE_ABSENT)
            elif char == ".":
                sequence.append(gap_char)
                state.append(STATE_KNOWN)
            else:
                sequence.append(char)
                state.append(STATE_KNOWN)

        seqs[allele] = "".join(sequence)
        states[allele] = "".join(state)

    return seqs, states


def load_alignment_txt(imgt_version: str, loc: str, seqtype: str = "prot"):
    """Retrieve an IPD-IMGT/HLA text alignment and parse it.

    :param imgt_version: IMGT/HLA database version, e.g. "3660"
    :param loc: HLA locus
    :param seqtype: "prot" for protein or "nuc" for nucleotide
    :return: tuple of (sequences, states), both dicts keyed by allele name
    """

    if seqtype not in ("prot", "nuc"):
        raise ValueError(f"{seqtype} is not a valid sequence type")

    # DRB1 and DRB3/4/5 share one file
    file_loc = ALIGNMENT_FILE_LOCUS.get(loc, loc)
    url = f"{IMGT_HLA_URL}/{imgt_version}/alignments/{file_loc}_{seqtype}.txt"

    try:
        response = requests.get(url, timeout=60)
        response.raise_for_status()
    except requests.RequestException as e:
        print(f"Error downloading {url}", e, file=sys.stderr)
        sys.exit(1)

    return parse_alignment_txt(response.text.splitlines())


def load_latest_version():
    """From py-ard. Get latest version of the IMGT/HLA database

    :return: latest version of the IMGT/HLA database
    :rtype: str
    """
    from urllib.request import urlopen

    version_txt = (
        "https://raw.githubusercontent.com/ANHIG/IMGTHLA/Latest/release_version.txt"
    )
    try:
        response = urlopen(version_txt, timeout=15)
    except URLError as e:
        print(f"Error downloading {version_txt}", e, file=sys.stderr)
        sys.exit(1)

    version = 0
    for line in response:
        l = line.decode("utf-8")
        if l.find("version:") != -1:
            # Version line looks like
            # # version: IPD-IMGT/HLA 3.51.0
            version = l.split()[-1].replace(".", "")
    return version
