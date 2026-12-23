from argparse import Namespace
import pandas as pd
import pytest

from resistogrid.combine import combine_matrices
from resistogrid.converter import convert_files, determine_file_type
from resistogrid.process_amrfinder_files import (
    process_amrfinder_files,
    read_amrfinder_file,
)
from resistogrid.process_pathogen_detection import (
    parse_pathogen_detection_file,
    process_pathogen_detection_files,
)


def make_args(**overrides) -> Namespace:
    defaults = {
        "output": None,
        "sankey_out": None,
        "key_file": None,
        "matrix_value": "detected",
        "gene_filter": None,
        "add_hierarchy": False,
        "hierarchy_counts": False,
        "element_type": None,
        "scope": None,
        "method": None,
        "min_target_len": None,
        "min_ref_len": None,
        "min_cov": None,
        "min_ident": None,
        "min_aln_len": None,
        "pd_genotypes": ["amr"],
        "pd_match_types": None,
        "pd_id_col": None,
    }
    defaults.update(overrides)
    return Namespace(**defaults)


def test_determine_file_type(
    amrfinder_plus_file, amrfinder_legacy_file, pd_isolates_file, tmp_path
):
    assert determine_file_type(amrfinder_plus_file) == "amrfinder_plus"
    assert determine_file_type(amrfinder_legacy_file) == "amrfinder_legacy"
    assert determine_file_type(pd_isolates_file) == "pathogen_detection"

    bogus = tmp_path / "other.tsv"
    bogus.write_text("colA\tcolB\n1\t2\n", encoding="utf-8")
    assert determine_file_type(bogus) == "unknown"


def test_amrfinder_legacy_and_filtering(amrfinder_legacy_file):
    df = read_amrfinder_file(amrfinder_legacy_file)
    assert not df.empty
    assert "blaOXA-181" in df["gene"].values

    args = make_args(matrix_value="identity", min_cov=90.0, scope="core")
    mat = process_amrfinder_files([(amrfinder_legacy_file, "amrfinder_legacy")], args)
    assert "3698257" in mat.index
    assert "blaOXA-181" in mat.columns
    assert mat.loc["3698257", "blaOXA-181"] == 100.0


def test_pd_isolates_tsv_filtered_by_gene(pd_isolates_file, tmp_path):
    output_matrix = tmp_path / "pd_bla_matrix.tsv"
    args = make_args(
        output=output_matrix,
        matrix_value="binary",
        gene_filter=["bla"],
        pd_id_col="BioSample",
    )

    convert_files([pd_isolates_file], args)
    assert output_matrix.is_file()

    result_df = pd.read_csv(output_matrix, sep="\t", index_col="Sample")
    expected_samples = {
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
    }
    assert set(result_df.index) == expected_samples
    assert result_df.loc["SAMN65732687", "blaCTX-M-15"] == 1
    assert result_df.loc["SAMN65732687", "blaOXA-48"] == 1
    assert (result_df.loc["SAMN65329391"] == 0).all()


def test_pd_match_type_filter(pd_isolates_file):
    args = make_args(pd_match_types=["POINT"], pd_id_col="BioSample")
    long_df, samples = parse_pathogen_detection_file(pd_isolates_file, args)
    assert len(samples) == 11
    assert not long_df.empty
    assert set(long_df["match_type"].unique()) == {"POINT"}

    mat = process_pathogen_detection_files([pd_isolates_file], args)
    assert "gyrA_S83L" in mat.columns


def test_amrfinder_batch_and_sankey(amrfinder_batch_files, tmp_path):
    output_matrix = tmp_path / "batch_matrix.tsv"
    sankey_file = tmp_path / "batch_sankey.tsv"

    args = make_args(
        output=output_matrix,
        sankey_out=sankey_file,
        matrix_value="binary",
        add_hierarchy=True,
        hierarchy_counts=True,
    )
    convert_files(amrfinder_batch_files, args)

    assert output_matrix.is_file()
    assert sankey_file.is_file()

    matrix_df = pd.read_csv(output_matrix, sep="\t", index_col="Sample")
    assert len(matrix_df) == 4
    assert any(col.endswith("_genes") for col in matrix_df.columns)
    assert any(col.endswith("_count") for col in matrix_df.columns)

    sankey_df = pd.read_csv(sankey_file, sep="\t")
    assert list(sankey_df.columns) == ["Sample", "Family", "Gene"]
    assert not sankey_df.empty


def test_pd_incompatible_matrix_value_raises(pd_isolates_file, tmp_path):
    args = make_args(output=tmp_path / "bad.tsv", matrix_value="identity")
    with pytest.raises(ValueError, match="Pathogen Detection"):
        convert_files([pd_isolates_file], args)


def test_combine_matrices_normalizes_missing():
    f1 = pd.DataFrame({"geneA": [1]}, index=pd.Index(["S1"], name="Sample"))
    f2 = pd.DataFrame({"geneB": [1]}, index=pd.Index(["S2"], name="Sample"))

    combined = combine_matrices([f1, f2], matrix_value="binary")
    assert list(combined.index) == ["S1", "S2"]
    assert list(combined.columns) == ["geneA", "geneB"]
    assert combined.loc["S1", "geneB"] == 0
    assert combined.loc["S2", "geneA"] == 0


def test_sankey_skipped_without_hierarchy_warns(
    amrfinder_batch_files, tmp_path, caplog
):
    output_matrix = tmp_path / "matrix.tsv"
    sankey_file = tmp_path / "skipped_sankey.tsv"

    args = make_args(
        output=output_matrix,
        sankey_out=sankey_file,
        matrix_value="binary",
        add_hierarchy=False,
    )

    with caplog.at_level("WARNING", logger="resistogrid.converter"):
        convert_files(amrfinder_batch_files, args)

    assert output_matrix.is_file()
    assert not sankey_file.exists()
    assert "Skipping --sankey-out" in caplog.text
    assert "-r/--add-hierarchy" in caplog.text
