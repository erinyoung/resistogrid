import pandas as pd
from resistogrid.add_heirarchy import add_hierarchy_columns, load_parent_map


def test_load_parent_map_custom_and_fallback(hierarchy_csv, tmp_path):
    mapping = load_parent_map(key_file=hierarchy_csv)
    assert mapping["blaTEM-1"] == "blaTEM"
    assert mapping["blaOXA-181"] == "blaOXA-48"

    missing = tmp_path / "does_not_exist.csv"
    fallback = load_parent_map(key_file=missing)
    assert isinstance(fallback, dict)
    assert len(fallback) > 0


def test_add_hierarchy_columns_binary_and_counts(hierarchy_csv):
    matrix = pd.DataFrame(
        {
            "blaOXA-181": [1, 0],
            "blaTEM-1": [1, 1],
            "tet(M)": [0, 0],
        },
        index=pd.Index(["S1", "S2"], name="Sample"),
    )

    out = add_hierarchy_columns(
        matrix=matrix,
        matrix_value="binary",
        key_file=hierarchy_csv,
        include_count_col=True,
    )

    assert out.loc["S1", "blaOXA-48"] == 1
    assert out.loc["S1", "blaOXA-48_genes"] == "blaOXA-181"
    assert out.loc["S1", "blaOXA-48_count"] == 1

    assert out.loc["S2", "blaOXA-48"] == 0
    assert out.loc["S2", "blaOXA-48_genes"] == ""
    assert out.loc["S2", "blaOXA-48_count"] == 0

    assert out.loc["S1", "blaTEM"] == 1
    assert out.loc["S2", "blaTEM"] == 1


def test_add_hierarchy_columns_identity_max(hierarchy_csv):
    matrix = pd.DataFrame(
        {
            "blaOXA-181": [98.5, 0.0],
            "blaTEM-1": [99.9, 95.0],
        },
        index=pd.Index(["S1", "S2"], name="Sample"),
    )

    out = add_hierarchy_columns(
        matrix=matrix,
        matrix_value="identity",
        key_file=hierarchy_csv,
    )
    assert out.loc["S1", "blaOXA-48"] == 98.5
    assert out.loc["S2", "blaOXA-48"] == 0.0
    assert out.loc["S1", "blaTEM"] == 99.9
