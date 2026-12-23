import io
from resistogrid.update_db import update_db


class _FakeResponse(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()
        return False


def test_update_db_writes_csv_and_version(monkeypatch, tmp_path):
    hierarchy_tsv = (
        b"node_id\tparent_node_id\tsymbol\tdb_version\n"
        b"blaTEM-1\tblaTEM\tblaTEM-1\t2026-10-29.1\n"
    )

    def fake_urlopen(req, timeout=30):
        url = req.full_url if hasattr(req, "full_url") else str(req)
        if url.endswith("version.txt"):
            return _FakeResponse(b"2026-10-29.1\n")
        return _FakeResponse(hierarchy_tsv)

    monkeypatch.setattr("urllib.request.urlopen", fake_urlopen)

    out_csv = update_db(target_dir=tmp_path)
    assert out_csv == tmp_path / "ncbi_hierarchy.csv"
    assert out_csv.is_file()
    assert (tmp_path / "ncbi_version.txt").read_text(
        encoding="utf-8"
    ).strip() == "2026-10-29.1"
