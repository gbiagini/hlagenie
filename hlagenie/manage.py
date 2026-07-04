"""Database management helpers: inspect and import HLAGenie databases.

These back the ``hlagenie-db`` command-line tool (``status`` and ``import``) but
are plain functions so they can be used from Python and tested directly.
"""

import re
import sqlite3

from .misc import get_data_dir
from .load import load_latest_version

# Representative tables used to report what a cached database contains.
_GROUP_TABLES = {
    "protein": "A_ungapped_mature",
    "gapped": "A_gapped_mature",
    "nucleotides": "A_ungapped_nuc",
}

_DB_NAME = re.compile(r"^hlagenie-(?P<version>[^-]+)(?:-imputed-(?P<method>.+))?\.db$")


def _human_size(num_bytes):
    size = float(num_bytes)
    for unit in ("B", "KB", "MB", "GB", "TB"):
        if size < 1024 or unit == "TB":
            return f"{size:.0f} {unit}" if unit == "B" else f"{size:.1f} {unit}"
        size /= 1024


def _table_exists(connection, name):
    row = connection.execute(
        "SELECT 1 FROM sqlite_master WHERE type='table' AND name=? LIMIT 1", (name,)
    ).fetchone()
    return row is not None


def inspect_database(path):
    """Return a summary dict for a single cached database file."""
    match = _DB_NAME.match(path.name)
    info = {
        "path": path,
        "version": match.group("version") if match else "?",
        "imputed": bool(match and match.group("method")),
        "imputation_method": match.group("method") if match else None,
        "size": path.stat().st_size,
        "contents": {},
        "user_version": None,
    }
    try:
        connection = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
        try:
            for group, table in _GROUP_TABLES.items():
                info["contents"][group] = _table_exists(connection, table)
            result = connection.execute("PRAGMA user_version").fetchone()
            info["user_version"] = result[0] if result else None
        finally:
            connection.close()
    except sqlite3.Error:
        info["contents"] = {group: False for group in _GROUP_TABLES}
    return info


def find_cached_databases(data_dir=None):
    """List the HLAGenie databases cached in the data directory."""
    directory = get_data_dir(data_dir)
    databases = [
        inspect_database(path) for path in sorted(directory.glob("hlagenie-*.db"))
    ]
    return databases


def database_status(data_dir=None):
    """Return the cache directory, the latest IMGT release, and cached databases."""
    directory = get_data_dir(data_dir)
    try:
        latest = load_latest_version()
    except (SystemExit, Exception):  # best effort; status must work offline
        latest = None
    return {
        "cache_dir": directory,
        "latest_version": latest,
        "databases": find_cached_databases(data_dir),
    }


def print_status(data_dir=None):
    """Print a human-readable database status report."""
    status = database_status(data_dir)
    print("HLAGenie database status")
    print(f"  cache directory: {status['cache_dir']}")
    print(f"  latest IMGT/HLA release: {status['latest_version'] or 'unknown (offline)'}")

    databases = status["databases"]
    if not databases:
        print("  no databases cached")
        return

    print(f"\n  cached databases ({len(databases)}):")
    header = f"    {'version':<12} {'size':>9}  protein  gapped  nucleotides"
    print(header)
    for db in databases:
        version = db["version"] + (
            f" (imputed:{db['imputation_method']})" if db["imputed"] else ""
        )
        contents = db["contents"]

        def mark(group):
            return "yes" if contents.get(group) else "no "

        print(
            f"    {version:<12} {_human_size(db['size']):>9}  "
            f"{mark('protein'):^7}  {mark('gapped'):^6}  {mark('nucleotides'):^11}"
        )


def prune_databases(data_dir=None, keep=1, dry_run=False):
    """Remove superseded cached databases, keeping the newest ``keep`` versions.

    Databases for the newest ``keep`` numeric versions (and their imputed
    variants) are retained; older ones are deleted. Non-numeric or user-specified
    databases are left untouched.

    :param data_dir: directory to prune (defaults to the cache)
    :param keep: number of newest versions to keep (default 1)
    :param dry_run: if True, report what would be removed without deleting
    :return: list of paths removed (or that would be removed)
    """
    databases = find_cached_databases(data_dir)
    versions = sorted(
        {info["version"] for info in databases if info["version"].isdigit()},
        key=int,
        reverse=True,
    )
    keep_versions = set(versions[:keep])

    removed = []
    for info in databases:
        if info["version"].isdigit() and info["version"] not in keep_versions:
            removed.append(info["path"])
            if not dry_run:
                info["path"].unlink()
    return removed


def resolve_imgt_version(imgt_version, data_dir=None):
    """Resolve an IMGT/HLA version, querying the latest release when unspecified.

    An explicit numeric (or dotted, e.g. ``"3.64.0"``) version is normalized and
    returned. Otherwise (``None`` or ``"Latest"``) the latest release is queried
    from IMGT. If that query fails -- for example when offline -- the newest
    already-cached database is used instead of failing.

    :param imgt_version: version string, ``None``, or ``"Latest"``
    :param data_dir: directory to search for cached databases when offline
    :return: the resolved numeric version string
    :raises RuntimeError: if the latest version cannot be queried and nothing is cached
    """
    if imgt_version:
        normalized = imgt_version.replace(".", "")
        if normalized.isdigit():
            return normalized

    try:
        return load_latest_version()
    except (SystemExit, Exception):  # offline (load_latest_version exits on error)
        cached = [
            info["version"]
            for info in find_cached_databases(data_dir)
            if info["version"].isdigit()
        ]
        if cached:
            return max(cached, key=int)
        raise RuntimeError(
            "Could not query the latest IMGT/HLA version and no database is cached; "
            "specify a version explicitly or connect to the internet"
        )


def import_database(imgt_version, data_dir=None, gapped=False, nucleotides=True):
    """Build or download the HLAGenie database for a version.

    Ensures the ungapped protein tables (and, by default, the nucleotide tables)
    exist for ``imgt_version``, downloading a prebuilt database when available or
    building it locally. Optionally also builds the gapped tables.

    :param imgt_version: IMGT/HLA version (e.g. ``"3640"`` or ``"Latest"``)
    :param data_dir: directory to store the database (defaults to the cache)
    :param gapped: also build the gapped tables
    :param nucleotides: also build the nucleotide tables
    :return: ``(version, path)`` of the imported database
    """
    import hlagenie

    version = resolve_imgt_version(imgt_version, data_dir)
    print(f"Importing IMGT/HLA {version} ...")

    genie = hlagenie.init(version, data_dir=data_dir)
    if nucleotides:
        _ = genie.nuc_seqs
    if gapped:
        hlagenie.init(version, data_dir=data_dir, ungap=False)

    path = get_data_dir(data_dir) / f"hlagenie-{version}.db"
    print(f"Done. Database at {path} ({_human_size(path.stat().st_size)}).")
    return version, path
