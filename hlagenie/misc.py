# adapted from py-ard (github.com/nmdp-bioinformatics/py-ard)

import pathlib  # for path manipulation
import tempfile  # for temporary directory access
from .load import load_latest_version  # to get latest IMGTHLA database version


# manipulate input of imgt_version
def get_imgt_version(imgt_version):
    if imgt_version:
        version = imgt_version.replace(".", "")
        if version.isdigit():
            return version
    # if no version specified, use latest
    return load_latest_version()


# define directory to store IMGT database
def get_data_dir(data_dir=None):
    # validate user-input directory
    if data_dir:
        path = pathlib.Path(data_dir)
        if not path.exists() or not path.is_dir():
            raise RuntimeError(f"{data_dir} is not a valid directory")
        data_dir = path
    # use default directory in /tmp if none specified
    else:
        data_dir = pathlib.Path(tempfile.gettempdir()) / "hlagenie"
    return data_dir


# directly from py-ard
def get_imgt_db_versions() -> list[str]:
    """
    Get a list of all available IMGT/HLA database versions

    :return: list of available IMGT/HLA database versions
    """
    import urllib.request
    import json

    req = urllib.request.Request(
        url="https://api.github.com/repos/ANHIG/IMGTHLA/branches?per_page=100"
    )
    res = urllib.request.urlopen(req, timeout=5)
    if res.status == 200:
        json_body = json.loads(res.read())
        versions = list(map(lambda x: x["name"], json_body))
        return versions


# find gap characters in sequence
def find_gaps(sequence: str):
    """
    Identify gap characters in the reference sequence, and return their indices

    :param sequence: reference sequence
    :return: list of gap indices
    """

    # create list of gap indices
    gaps = [i for i, x in enumerate(sequence) if x == "-"]

    return gaps


def remove_reference_gaps(sequence: str, ref_seq: str) -> str:
    """
    Remove the reference gap columns from an aligned sequence

    Every reference gap column up to the last reference residue is dropped,
    whatever the allele has there, so that position N of the result is
    position N of the reference (IPD-IMGT/HLA numbering). Residues an allele
    has inserted relative to the reference are not part of the result.

    Columns after the last reference residue (a C-terminal extension) are
    kept only where the allele has a residue.

    :param sequence: aligned sequence of an allele
    :param ref_seq: aligned reference sequence
    :return: sequence without the reference gap columns
    """

    return "".join([sequence[i] for i in kept_columns(sequence, ref_seq)])


def kept_columns(sequence: str, ref_seq: str) -> list[int]:
    """Columns of an aligned sequence that survive :func:`remove_reference_gaps`

    Kept separate so that a parallel string, such as the per-column state
    mask, can be cut to the same columns with :func:`apply_columns`.

    :param sequence: aligned sequence of an allele
    :param ref_seq: aligned reference sequence
    :return: list of column indices to keep, in order
    """

    if len(sequence) != len(ref_seq):
        raise ValueError(
            f"aligned sequence has {len(sequence)} columns, "
            f"reference has {len(ref_seq)}"
        )

    # reference gap columns
    gaps = set(find_gaps(ref_seq))

    # number of columns up to and including the last reference residue
    ref_end = len(ref_seq.rstrip("-"))

    return [
        i
        for i, char in enumerate(sequence)
        if ((i not in gaps) if i < ref_end else (char != "-"))
    ]


def apply_columns(string: str, columns: list[int]) -> str:
    """Cut a per-column string down to the given columns

    :param string: one character per alignment column
    :param columns: column indices from :func:`kept_columns`
    :return: the string restricted to those columns
    """

    return "".join([string[i] for i in columns])


# get default database directory
def get_default_db_directory():
    return pathlib.Path(tempfile.gettempdir()) / "hlagenie"


def regex_gen(first_ten: str):
    """
    Generate a regex for adjusting to the mature protein sequence

    :param first_ten: first ten amino acids of the mature protein sequence
    :return: regex for adjusting to the mature protein sequence
    """

    # TODO - Comment this code
    regex = ""
    for i in range(10):
        regex += f"{first_ten[i]}[^{first_ten}]*?"
    return regex


def coordinate(sequence: str, regex: str):
    """
    Find the start coordinates of the mature protein sequence

    :param regex: regex for adjusting to the mature protein sequence
    :param sequence: reference sequence
    :return: start coordinates of the mature protein sequence
    """

    import re  # for regex matching

    # find match
    match = re.search(regex, sequence)

    # if match is found, return start coordinate
    start = match.start()

    return start


def coordinate_end(sequence: str, regex: str):
    """
    Find the end coordinates of either the ARD or XRD based on a regular expression

    :param regex: regex for identifying the end of a domain
    :param sequence: reference sequence
    :return: end coordinates of the domain
    """

    import re  # for regex matching

    # find match
    match = re.search(regex, sequence)

    # if match is found, return end coordinate
    end = match.span()[1]

    return end
