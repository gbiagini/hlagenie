"""Download-on-first-use of a prebuilt HLAGenie database.

Building a database from the IMGT/HLA alignments takes tens of seconds. To make
first use fast, a database can be built once and published as a gzip-compressed
GitHub release asset; HLAGenie then downloads that ready-made file the first time
a version is requested instead of rebuilding it.

The download is best-effort: if no asset exists for the requested version, or the
network is unavailable, or the file fails verification, HLAGenie silently falls
back to building the database locally (the historical behaviour).

The asset URL is ``<base>/hlagenie-<version>.db.gz`` where ``<base>`` defaults to
this project's ``prebuilt-db`` release and can be overridden with the
``HLAGENIE_DB_URL`` environment variable.
"""

import gzip
import os
import pathlib
import shutil
import sqlite3

import requests

DEFAULT_DB_BASE_URL = (
    "https://github.com/gbiagini/hlagenie/releases/download/prebuilt-db"
)


def _base_url():
    return os.environ.get("HLAGENIE_DB_URL", DEFAULT_DB_BASE_URL).rstrip("/")


def prebuilt_db_url(imgt_version: str) -> str:
    """Return the download URL for the prebuilt database of a version."""
    return f"{_base_url()}/hlagenie-{imgt_version}.db.gz"


def _verify_db(db_path, imgt_version) -> bool:
    """Check that a database file is usable and stamped with the right version."""
    try:
        connection = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
        try:
            version = connection.execute("PRAGMA user_version").fetchone()[0]
        finally:
            connection.close()
    except sqlite3.Error:
        return False
    return version == int(imgt_version)


def _cleanup(*paths):
    for path in paths:
        try:
            os.remove(path)
        except OSError:
            pass


def download_prebuilt_db(imgt_version: str, dest_path, timeout: int = 30) -> bool:
    """Try to download and install the prebuilt database for ``imgt_version``.

    Streams the gzip-compressed asset, decompresses it, and atomically moves it
    into place at ``dest_path``. Returns ``True`` on success and ``False`` for any
    failure (missing asset, network error, corrupt or wrong-version file). Never
    raises, so callers can treat a ``False`` result as "build it locally".
    """
    url = prebuilt_db_url(imgt_version)
    dest = pathlib.Path(dest_path)
    gz_tmp = dest.with_name(dest.name + ".gz.part")
    db_tmp = dest.with_name(dest.name + ".part")

    try:
        with requests.get(url, stream=True, timeout=timeout) as response:
            if response.status_code != 200:
                return False
            with open(gz_tmp, "wb") as compressed:
                for chunk in response.iter_content(chunk_size=1 << 16):
                    compressed.write(chunk)

        with gzip.open(gz_tmp, "rb") as source, open(db_tmp, "wb") as target:
            shutil.copyfileobj(source, target)

        if not _verify_db(db_tmp, imgt_version):
            _cleanup(gz_tmp, db_tmp)
            return False

        os.replace(db_tmp, dest)
        _cleanup(gz_tmp)
        return True
    except (requests.RequestException, OSError, gzip.BadGzipFile):
        _cleanup(gz_tmp, db_tmp)
        return False


def export_db(imgt_version: str, output_path=None, data_dir=None) -> pathlib.Path:
    """Build and export a prebuilt database asset for a version (maintainer tool).

    Builds the database (including the lazily-loaded nucleotide tables so the
    asset is complete), then writes a gzip-compressed copy suitable for uploading
    as a ``prebuilt-db`` release asset. Returns the path to the ``.db.gz`` file.

    :param imgt_version: IMGT/HLA version to build
    :param output_path: destination ``.db.gz`` path (defaults to the cwd)
    :param data_dir: directory the database is built in (defaults to the cache)
    :return: path to the written ``.db.gz``
    """
    import hlagenie
    from .misc import get_data_dir

    genie = hlagenie.init(imgt_version, data_dir=data_dir)
    # Materialize the lazy nucleotide tables so the exported DB is complete.
    _ = genie.nuc_seqs
    genie.db_connection.commit()

    db_path = get_data_dir(data_dir) / f"hlagenie-{imgt_version}.db"
    if output_path is None:
        output_path = pathlib.Path.cwd() / f"hlagenie-{imgt_version}.db.gz"
    output_path = pathlib.Path(output_path)

    with open(db_path, "rb") as source, gzip.open(output_path, "wb") as target:
        shutil.copyfileobj(source, target)

    return output_path
