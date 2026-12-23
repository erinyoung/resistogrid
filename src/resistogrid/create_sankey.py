from __future__ import annotations

import logging
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd

from resistogrid.add_heirarchy import ROOT_PARENTS, load_parent_map

logger = logging.getLogger(__name__)

SANKEY_COLUMNS = ["Sample", "Family", "Gene"]


def _is_present_cell(val: object, matrix_value: str) -> bool:
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return False
    if matrix_value == "detected":
        return str(val).strip().lower() not in {"", "not detected", "0", "false", "nan"}
    try:
        return float(val) > 0
    except (TypeError, ValueError):
        return bool(str(val).strip())


def build_sankey_df(
    matrix: pd.DataFrame,
    matrix_value: str = "detected",
    key_file: Optional[Path] = None,
    parent_map: Optional[Dict[str, str]] = None,
    exclude_hierarchy_cols: bool = True,
) -> pd.DataFrame:
    """Build a deduplicated 3-column (Sample, Family, Gene) DataFrame from a matrix."""
    if matrix.empty or matrix.shape[1] == 0:
        return pd.DataFrame(columns=SANKEY_COLUMNS)

    resolved_parents = (
        parent_map if parent_map is not None else load_parent_map(key_file=key_file)
    )

    gene_cols: List[str] = []
    for col in matrix.columns:
        col_str = str(col)
        if exclude_hierarchy_cols and (
            col_str.endswith("_genes") or col_str.endswith("_count")
        ):
            continue
        if col_str in resolved_parents.values():
            continue
        gene_cols.append(col_str)

    edges: List[Tuple[str, str, str]] = []
    seen: set[Tuple[str, str, str]] = set()

    for sample in matrix.index:
        sample_str = str(sample)
        for gene in gene_cols:
            if not _is_present_cell(matrix.at[sample, gene], matrix_value):
                continue
            parent = resolved_parents.get(gene, "")
            family = parent if (parent and parent.upper() not in ROOT_PARENTS) else gene
            edge = (sample_str, family, gene)
            if edge not in seen:
                seen.add(edge)
                edges.append(edge)

    return pd.DataFrame(edges, columns=SANKEY_COLUMNS)


def write_sankey_tsv(
    matrix: pd.DataFrame,
    output_path: Path,
    matrix_value: str = "detected",
    key_file: Optional[Path] = None,
    parent_map: Optional[Dict[str, str]] = None,
) -> Path:
    """Generate and write the Sankey 3-column TSV (or static SVG/PNG if requested)."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    sankey_df = build_sankey_df(
        matrix=matrix,
        matrix_value=matrix_value,
        key_file=key_file,
        parent_map=parent_map,
    )

    if out.suffix.lower() in {".svg", ".png"}:
        return write_static_sankey(sankey_df, out)

    sankey_df.to_csv(out, sep="\t", index=False)
    logger.info("Wrote %d Sankey edge(s) to: %s", len(sankey_df), out)
    return out
