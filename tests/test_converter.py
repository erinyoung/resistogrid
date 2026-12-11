import pandas as pd
import pytest
from resistogrid.converter import process_amrfinder_files, read_and_normalize


def test_pd_isolates_tsv_filtered_by_gene(pd_isolates_file, tmp_path):
    """Test pivoting tests/data/pd/isolates.tsv with gene_filter='bla'."""
    output_matrix = tmp_path / "pd_bla_matrix.tsv"

    process_amrfinder_files(
        files=[pd_isolates_file],
        output=output_matrix,
        matrix_value="binary",
        group_by="hierarchical",
        gene_filter="bla",
    )

    assert output_matrix.is_file()
    result_df = pd.read_csv(output_matrix, sep="\t", index_col="Sample")

    # All 11 BioSample rows from isolates.tsv should be present, even when a sample has no 'bla' hits
    expected_samples = [
        "SAMN65732687",
        "SAMN64992578",
        "SAMN64992579",
        "SAMN65329391",
        "SAMN65732689",
        "SAMN65732688",
        "SAMN65329390",
        "SAMN65875413",
        "SAMN64992580",
        "SAMN65329394",
        "SAMN64992577",
    ]
    assert set(result_df.index) == set(expected_samples)
    assert len(result_df) == 11

    # SAMN65329391 has no bla genes in isolates.tsv, so its bla gene columns should be 0
    gene_cols = [
        c for c in result_df.columns
        if not c.endswith("_fam") and not c.endswith("_fam_elements")
    ]
    assert len(gene_cols) > 0
    assert (result_df.loc["SAMN65329391", gene_cols] == 0).all()

    # SAMN65732687 has blaCTX-M-15 and blaOXA-48
    assert "blaCTX-M-15" in result_df.columns
    assert result_df.loc["SAMN65732687", "blaCTX-M-15"] == 1
    assert result_df.loc["SAMN65732687", "blaOXA-48"] == 1


def test_amrfinder_batch_txt_files_and_sankey(amrfinder_batch_files, tmp_path):
    """Test batch processing of all 4 files in tests/data/amrfinder/*_amrfinder.txt."""
    output_matrix = tmp_path / "batch_matrix.tsv"
    sankey_file = tmp_path / "batch_sankey.tsv"

    process_amrfinder_files(
        files=amrfinder_batch_files,
        output=output_matrix,
        matrix_value="binary",
        group_by="hierarchical",
        sankey_out=sankey_file,
    )

    assert output_matrix.is_file()
    assert sankey_file.is_file()

    matrix_df = pd.read_csv(output_matrix, sep="\t", index_col="Sample")
    assert not matrix_df.empty
    # Verify hierarchy columns (_fam and _fam_elements) are produced
    assert any(col.endswith("_fam") for col in matrix_df.columns)
    assert any(col.endswith("_fam_elements") for col in matrix_df.columns)

    sankey_df = pd.read_csv(sankey_file, sep="\t")
    assert list(sankey_df.columns) == ["Source", "Family", "Target"]
    assert not sankey_df.empty


def test_process_dataframe_input_directly(pd_isolates_file, tmp_path):
    """Test passing a pandas.DataFrame directly into read_and_normalize and process_amrfinder_files."""
    in_df = pd.read_csv(pd_isolates_file, sep="\t", dtype=str, keep_default_na=False)

    norm_df, samples = read_and_normalize(in_df)
    assert not norm_df.empty
    assert len(samples) == len(in_df)

    output_matrix = tmp_path / "from_df_matrix.tsv"
    result_matrix = process_amrfinder_files(
        files=[in_df],
        output=output_matrix,
        matrix_value="binary",
        group_by="hierarchical",
        gene_filter="bla",
    )

    assert isinstance(result_matrix, pd.DataFrame)
    assert output_matrix.is_file()
    assert len(result_matrix) == len(in_df)
    