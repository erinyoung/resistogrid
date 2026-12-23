import pandas as pd
from resistogrid.converter import expand_file_inputs
from resistogrid.io import export_matrix


def test_expand_file_inputs_and_dedup(tmp_path):
    sub_dir = tmp_path / "batch"
    sub_dir.mkdir()

    file1 = tmp_path / "sample1.tsv"
    file2 = sub_dir / "sample2.txt"
    file_ignored = sub_dir / "sample3.pdf"

    file1.touch()
    file2.touch()
    file_ignored.touch()

    expanded = expand_file_inputs([tmp_path, file1])
    resolved = {p.resolve() for p in expanded}

    assert file1.resolve() in resolved
    assert file2.resolve() not in resolved
    assert file_ignored.resolve() not in resolved
    assert len(expanded) == 1


def test_export_matrix_tsv_and_csv(tmp_path):
    df = pd.DataFrame({"blaTEM-1": [1, 0]}, index=pd.Index(["S1", "S2"], name="Sample"))

    tsv_path = tmp_path / "out.tsv"
    csv_path = tmp_path / "out.csv"

    export_matrix(df, tsv_path)
    export_matrix(df, csv_path)

    loaded_tsv = pd.read_csv(tsv_path, sep="\t", index_col="Sample")
    loaded_csv = pd.read_csv(csv_path, sep=",", index_col="Sample")

    pd.testing.assert_frame_equal(loaded_tsv, df)
    pd.testing.assert_frame_equal(loaded_csv, df)
