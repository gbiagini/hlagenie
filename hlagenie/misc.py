# adapted from py-ard (github.com/nmdp-bioinformatics/py-ard)

import os  # for environment variables
import sys  # for platform detection
import pathlib  # for path manipulation
from .load import load_latest_version  # to get latest IMGTHLA database version


# determine the persistent per-user cache directory for HLAGenie databases
def get_cache_dir():
    """Return the persistent per-user cache directory for HLAGenie databases.

    Unlike a temporary directory, this survives reboots so a downloaded or built
    database is only fetched once. The location can be overridden with the
    ``HLAGENIE_CACHE_DIR`` environment variable.
    """
    override = os.environ.get("HLAGENIE_CACHE_DIR")
    if override:
        return pathlib.Path(override)

    if sys.platform == "win32":
        base = os.environ.get("LOCALAPPDATA") or str(
            pathlib.Path.home() / "AppData" / "Local"
        )
    elif sys.platform == "darwin":
        base = str(pathlib.Path.home() / "Library" / "Caches")
    else:
        base = os.environ.get("XDG_CACHE_HOME") or str(pathlib.Path.home() / ".cache")

    return pathlib.Path(base) / "hlagenie"


# manipulate input of imgt_version
def get_imgt_version(imgt_version):
    if imgt_version:
        version = imgt_version.replace(".", "")
        if version.isdigit():
            return version
    # if no version specified, use latest
    return load_latest_version()


# resolve the directory used to store the HLAGenie database
def get_data_dir(data_dir=None):
    """Resolve and prepare the directory used to store HLAGenie databases.

    A user-supplied ``data_dir`` takes precedence (``~`` is expanded); otherwise
    the persistent per-user cache directory is used (see :func:`get_cache_dir`,
    overridable with ``HLAGENIE_CACHE_DIR``). The directory is created if it does
    not exist. A ``RuntimeError`` is raised if the path already exists but is not
    a directory.

    :param data_dir: user-specified directory, or ``None`` for the default cache
    :return: a :class:`pathlib.Path` to the (existing) directory
    """
    if data_dir:
        data_dir = pathlib.Path(data_dir).expanduser()
        if data_dir.exists() and not data_dir.is_dir():
            raise RuntimeError(f"{data_dir} exists but is not a directory")
    else:
        data_dir = get_cache_dir()

    data_dir.mkdir(parents=True, exist_ok=True)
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


# get default database directory
def get_default_db_directory():
    return get_cache_dir()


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
