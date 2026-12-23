import pandas as pd
from resistogrid.create_sankey import SANKEY_COLUMNS, build_sankey_df, write_sankey_tsv


def test_build_sankey_df_deduplicates_and_maps_families(hierarchy_csv):
    matrix = pd.DataFrame(
        {
            "blaOXA-181": [1, 0],
            "blaTEM-1": [1, 1],
            "orphanGene": [1, 0],
            "blaOXA-48": [1, 0],
            "blaOXA-48_genes": ["blaOXA-181", ""],
        },
        index=pd.Index(["S1", "S2"], name="Sample"),
    )

    sankey = build_sankey_df(
        matrix=matrix, matrix_value="binary", key_file=hierarchy_csv
    )
    assert list(sankey.columns) == SANKEY_COLUMNS

    edges = {(r.Sample, r.Family, r.Gene) for r in sankey.itertuples(index=False)}
    assert ("S1", "blaOXA-48", "blaOXA-181") in edges
    assert ("S1", "blaTEM", "blaTEM-1") in edges
    assert ("S1", "orphanGene", "orphanGene") in edges
    assert ("S2", "blaTEM", "blaTEM-1") in edges
    assert all(sample != "S2" or gene == "blaTEM-1" for sample, _, gene in edges)


def test_write_sankey_tsv(hierarchy_csv, tmp_path):
    matrix = pd.DataFrame(
        {"blaTEM-1": ["Detected"]},
        index=pd.Index(["S1"], name="Sample"),
    )
    out_path = tmp_path / "nested" / "sankey.tsv"
    written = write_sankey_tsv(
        matrix, out_path, matrix_value="detected", key_file=hierarchy_csv
    )

    assert written == out_path
    assert out_path.is_file()
    df = pd.read_csv(out_path, sep="\t")
    assert list(df.columns) == ["Sample", "Family", "Gene"]
    assert len(df) == 1
