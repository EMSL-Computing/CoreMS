"""The lipid reference download is kept only when it is a real sqlite file."""

from pathlib import Path

import pytest

from conftest import _is_lipidomics_sqlite


def test_lipidomics_sqlite_rejects_a_short_download(tmp_path):
    html = tmp_path / "202412_lipid_ref.sqlite"
    html.write_text("<html>moved</html>", encoding="utf-8")
    assert _is_lipidomics_sqlite(html) is False

    header_only = tmp_path / "header.sqlite"
    header_only.write_bytes(b"SQLite format 3\x00")
    assert _is_lipidomics_sqlite(header_only) is False


def test_local_lipidomics_sqlite_is_a_database():
    sqlite_path = Path("tests/tests_data/lcms/202412_lipid_ref.sqlite")
    if not sqlite_path.is_file():
        pytest.skip("lipid reference sqlite is not downloaded")
    assert _is_lipidomics_sqlite(sqlite_path) is True
