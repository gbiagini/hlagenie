"""Tests for the persistent cache location and prebuilt-DB download logic.

All offline: the download test points at a closed local port so it fails fast
via the same path a missing asset would (falling back to a local build).
"""

import sqlite3

from hlagenie import prebuilt
from hlagenie.misc import get_cache_dir, get_default_db_directory


class TestCacheDir:
    def test_default_ends_with_hlagenie(self):
        assert get_cache_dir().name == "hlagenie"

    def test_default_is_persistent_not_tmp(self):
        # The cache must not live under a temporary directory (which is wiped on
        # reboot), so a downloaded/built DB is fetched only once.
        assert "/tmp/" not in str(get_cache_dir())

    def test_env_override(self, monkeypatch, tmp_path):
        monkeypatch.setenv("HLAGENIE_CACHE_DIR", str(tmp_path))
        assert get_cache_dir() == tmp_path
        assert get_default_db_directory() == tmp_path


class TestPrebuiltUrl:
    def test_url_format(self, monkeypatch):
        monkeypatch.setenv("HLAGENIE_DB_URL", "https://example.com/dbs/")
        assert (
            prebuilt.prebuilt_db_url("3640") == "https://example.com/dbs/hlagenie-3640.db.gz"
        )


class TestVerifyDb:
    def _make_db(self, path, user_version):
        conn = sqlite3.connect(str(path))
        conn.execute(f"PRAGMA user_version={user_version}")
        conn.commit()
        conn.close()

    def test_matching_version(self, tmp_path):
        db = tmp_path / "ok.db"
        self._make_db(db, 3640)
        assert prebuilt._verify_db(db, "3640") is True

    def test_wrong_version(self, tmp_path):
        db = tmp_path / "wrong.db"
        self._make_db(db, 3510)
        assert prebuilt._verify_db(db, "3640") is False

    def test_missing_file(self, tmp_path):
        assert prebuilt._verify_db(tmp_path / "nope.db", "3640") is False


class TestDownloadFallback:
    def test_unreachable_returns_false_and_writes_nothing(
        self, monkeypatch, tmp_path
    ):
        # Closed port -> connection refused -> False (the "no asset" fallback path).
        monkeypatch.setenv("HLAGENIE_DB_URL", "http://127.0.0.1:1")
        dest = tmp_path / "hlagenie-3640.db"
        assert prebuilt.download_prebuilt_db("3640", dest, timeout=2) is False
        assert not dest.exists()
