from pathlib import Path
import pytest

from resistogrid.cli import build_parser, main


def test_cli_parser_defaults():
    parser = build_parser()
    args = parser.parse_args(["-f", "input1.tsv", "input2.tsv"])

    assert args.files == [Path("input1.tsv"), Path("input2.tsv")]
    assert args.output == Path("resistogrid_matrix.tsv")
    assert args.matrix_value == "detected"
    assert args.add_hierarchy is False
    assert args.hierarchy_counts is False
    assert args.sankey_out is None
    assert args.pd_genotypes == ["amr"]


def test_cli_parser_custom_options():
    parser = build_parser()
    args = parser.parse_args(
        [
            "-f",
            "input.tsv",
            "-o",
            "out.tsv",
            "-m",
            "binary",
            "-r",
            "--hierarchy-counts",
            "--sankey-out",
            "sankey.tsv",
            "--min-cov",
            "90.0",
            "--min-ident",
            "95.0",
            "-s",
            "core",
            "-p",
            "amr",
            "virulence",
            "--pd-match-types",
            "complete",
            "point",
            "--pd-id-col",
            "BioSample",
        ]
    )

    assert args.matrix_value == "binary"
    assert args.add_hierarchy is True
    assert args.hierarchy_counts is True
    assert args.sankey_out == Path("sankey.tsv")
    assert args.min_cov == 90.0
    assert args.min_ident == 95.0
    assert args.scope == "core"
    assert args.pd_genotypes == ["amr", "virulence"]
    assert args.pd_match_types == ["COMPLETE", "POINT"]
    assert args.pd_id_col == "BioSample"


def test_cli_update_db_default(monkeypatch):
    called = {}

    def fake_update_db(target_dir=None):
        called["target_dir"] = target_dir
        return Path("/tmp/ncbi_hierarchy.csv")

    monkeypatch.setattr("resistogrid.cli.update_db", fake_update_db)

    with pytest.raises(SystemExit) as exc:
        main(["--update-db"])
    assert exc.value.code == 0
    assert called["target_dir"] is None


def test_cli_update_db_custom_dir(monkeypatch, tmp_path):
    called = {}

    def fake_update_db(target_dir=None):
        called["target_dir"] = target_dir
        return tmp_path / "ncbi_hierarchy.csv"

    monkeypatch.setattr("resistogrid.cli.update_db", fake_update_db)

    with pytest.raises(SystemExit) as exc:
        main(["-u", str(tmp_path)])
    assert exc.value.code == 0
    assert called["target_dir"] == tmp_path


def test_cli_missing_files_errors(capsys):
    with pytest.raises(SystemExit) as exc:
        main([])
    assert exc.value.code == 2
    err = capsys.readouterr().err
    assert "-f/--files" in err
