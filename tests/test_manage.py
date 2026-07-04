"""Tests for hlagenie.manage (database status and import).

The inspection helpers run offline against synthetic database files; the actual
import is network-marked (it may build a database).
"""

import sqlite3

import pytest

from hlagenie import db, manage


def _make_db(path, groups, user_version=9999):
    """Create a synthetic HLAGenie database file with the given table groups."""
    connection = sqlite3.connect(str(path))
    connection.execute(f"PRAGMA user_version={user_version}")
    table_for = {
        "protein": "A_ungapped_mature",
        "gapped": "A_gapped_mature",
        "nucleotides": "A_ungapped_nuc",
    }
    for group in groups:
        db.save_dict(connection, table_for[group], {"A*01:01": "G"}, ("allele", "seq"))
    connection.commit()
    connection.close()


class TestHumanSize:
    def test_units(self):
        assert manage._human_size(0) == "0 B"
        assert manage._human_size(1536) == "1.5 KB"
        assert manage._human_size(5 * 1024 * 1024) == "5.0 MB"


class TestInspectDatabase:
    def test_parses_version_and_contents(self, tmp_path):
        path = tmp_path / "hlagenie-3640.db"
        _make_db(path, {"protein", "nucleotides"}, user_version=3640)
        info = manage.inspect_database(path)
        assert info["version"] == "3640"
        assert info["imputed"] is False
        assert info["user_version"] == 3640
        assert info["contents"] == {
            "protein": True,
            "gapped": False,
            "nucleotides": True,
        }
        assert info["size"] > 0

    def test_parses_imputed_name(self, tmp_path):
        path = tmp_path / "hlagenie-3640-imputed-nearest.db"
        _make_db(path, {"protein"})
        info = manage.inspect_database(path)
        assert info["version"] == "3640"
        assert info["imputed"] is True
        assert info["imputation_method"] == "nearest"


class TestFindCachedDatabases:
    def test_finds_and_sorts(self, tmp_path):
        _make_db(tmp_path / "hlagenie-3610.db", {"protein"})
        _make_db(tmp_path / "hlagenie-3640.db", {"protein", "gapped"})
        found = manage.find_cached_databases(tmp_path)
        assert [d["version"] for d in found] == ["3610", "3640"]
        assert found[1]["contents"]["gapped"] is True

    def test_empty_directory(self, tmp_path):
        assert manage.find_cached_databases(tmp_path) == []


class TestDatabaseStatus:
    def test_structure_offline(self, tmp_path, monkeypatch):
        # Simulate no network: latest version unavailable -> None, still reports.
        monkeypatch.setattr(
            manage, "load_latest_version", lambda: (_ for _ in ()).throw(SystemExit(1))
        )
        _make_db(tmp_path / "hlagenie-3640.db", {"protein"})
        status = manage.database_status(tmp_path)
        assert status["cache_dir"] == tmp_path
        assert status["latest_version"] is None
        assert len(status["databases"]) == 1

    def test_print_status_runs(self, tmp_path, monkeypatch, capsys):
        monkeypatch.setattr(manage, "load_latest_version", lambda: "3640")
        _make_db(tmp_path / "hlagenie-3640.db", {"protein", "gapped", "nucleotides"})
        manage.print_status(tmp_path)
        out = capsys.readouterr().out
        assert "3640" in out
        assert "cache directory" in out


class TestResolveImgtVersion:
    def test_numeric_passthrough(self):
        assert manage.resolve_imgt_version("3640") == "3640"

    def test_dotted_is_normalized(self):
        assert manage.resolve_imgt_version("3.64.0") == "3640"

    def test_queries_latest_when_unspecified(self, monkeypatch):
        monkeypatch.setattr(manage, "load_latest_version", lambda: "3700")
        assert manage.resolve_imgt_version(None) == "3700"
        assert manage.resolve_imgt_version("Latest") == "3700"

    def test_offline_falls_back_to_newest_cached(self, tmp_path, monkeypatch):
        def offline():
            raise SystemExit(1)

        monkeypatch.setattr(manage, "load_latest_version", offline)
        _make_db(tmp_path / "hlagenie-3610.db", {"protein"})
        _make_db(tmp_path / "hlagenie-3640.db", {"protein"})
        assert manage.resolve_imgt_version(None, tmp_path) == "3640"

    def test_offline_without_cache_raises(self, tmp_path, monkeypatch):
        def offline():
            raise SystemExit(1)

        monkeypatch.setattr(manage, "load_latest_version", offline)
        with pytest.raises(RuntimeError):
            manage.resolve_imgt_version(None, tmp_path)


class TestPruneDatabases:
    def _seed(self, tmp_path, versions):
        for version in versions:
            _make_db(tmp_path / f"hlagenie-{version}.db", {"protein"})

    def test_keeps_newest_removes_older(self, tmp_path):
        self._seed(tmp_path, ["3600", "3610", "3640"])
        removed = manage.prune_databases(tmp_path, keep=1)
        assert {p.name for p in removed} == {"hlagenie-3600.db", "hlagenie-3610.db"}
        assert (tmp_path / "hlagenie-3640.db").exists()
        assert not (tmp_path / "hlagenie-3600.db").exists()

    def test_keep_n(self, tmp_path):
        self._seed(tmp_path, ["3600", "3610", "3640"])
        removed = manage.prune_databases(tmp_path, keep=2)
        assert {p.name for p in removed} == {"hlagenie-3600.db"}

    def test_dry_run_removes_nothing(self, tmp_path):
        self._seed(tmp_path, ["3600", "3640"])
        removed = manage.prune_databases(tmp_path, keep=1, dry_run=True)
        assert {p.name for p in removed} == {"hlagenie-3600.db"}
        assert (tmp_path / "hlagenie-3600.db").exists()  # not actually deleted

    def test_nothing_to_prune(self, tmp_path):
        self._seed(tmp_path, ["3640"])
        assert manage.prune_databases(tmp_path, keep=1) == []

    def test_imputed_variant_pruned_with_old_version(self, tmp_path):
        self._seed(tmp_path, ["3600", "3640"])
        _make_db(tmp_path / "hlagenie-3600-imputed-nearest.db", {"protein"})
        removed = {p.name for p in manage.prune_databases(tmp_path, keep=1)}
        assert removed == {"hlagenie-3600.db", "hlagenie-3600-imputed-nearest.db"}
        assert (tmp_path / "hlagenie-3640.db").exists()


@pytest.mark.network
class TestImportDatabase:
    def test_import_returns_path(self):
        # Uses the default cache; fast when already built.
        version, path = manage.import_database("3640")
        assert version == "3640"
        assert path.exists()
        assert path.name == "hlagenie-3640.db"
