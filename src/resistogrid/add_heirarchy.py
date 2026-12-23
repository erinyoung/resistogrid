from __future__ import annotations

import logging
from importlib.resources import as_file, files
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd

logger = logging.getLogger(__name__)

ROOT_PARENTS = {"", "ALL", "AMR", "STRESS", "VIRULENCE", "ROOT"}


def load_parent_map(key_file: Optional[Path] = None) -> Dict[str, str]:
    """Load a node_id -> parent_node_id mapping from ncbi_hierarchy.csv."""
    path_to_load: Optional[Path] = None

    if key_file is not None:
        if key_file.is_file():
            path_to_load = key_file
        else:
            logger.warning(
                "Custom key file '%s' not found; falling back to package hierarchy.",
                key_file,
            )

    if path_to_load is None:
        try:
            resource = files("resistogrid").joinpath("data", "ncbi_hierarchy.csv")
            with as_file(resource) as pkg_path:
                if pkg_path.is_file():
                    path_to_load = pkg_path
        except Exception:
            pass

    if path_to_load is None:
        local_default = Path(__file__).resolve().parent / "data" / "ncbi_hierarchy.csv"
        if local_default.is_file():
            path_to_load = local_default

    if path_to_load is None:
        logger.warning(
            "Could not locate ncbi_hierarchy.csv; skipping hierarchy mapping."
        )
        return {}

    df = pd.read_csv(path_to_load, dtype=str, encoding="utf-8-sig").fillna("")
    if "node_id" not in df.columns or "parent_node_id" not in df.columns:
        logger.warning(
            "Hierarchy file '%s' missing required node_id/parent_node_id columns.",
            path_to_load,
        )
        return {}

    mapping: Dict[str, str] = {}
    for node_id, parent_id in zip(
        df["node_id"].str.strip(), df["parent_node_id"].str.strip()
    ):
        if node_id and parent_id:
            mapping[node_id] = parent_id

    logger.debug("Loaded %d node->parent mappings from %s", len(mapping), path_to_load)
    return mapping


def _is_gene_present(val: object, matrix_value: str) -> bool:
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return False
    if matrix_value == "detected":
        return str(val).strip().lower() not in {"", "not detected", "0", "false", "nan"}
    try:
        return float(val) > 0
    except (TypeError, ValueError):
        return bool(str(val).strip())


def _numeric_value(val: object, matrix_value: str) -> float:
    if not _is_gene_present(val, matrix_value):
        return 0.0
    if matrix_value in {"detected", "binary"}:
        return 1.0
    try:
        return float(val)
    except (TypeError, ValueError):
        return 1.0


def add_hierarchy_columns(
    matrix: pd.DataFrame,
    matrix_value: str = "detected",
    key_file: Optional[Path] = None,
    gene_sep: str = "; ",
    include_count_col: bool = False,
    include_gene_matrix: bool = True,
) -> pd.DataFrame:
    """Append <family> and <family>_genes (and optional <family>_count) columns."""
    if matrix.empty or matrix.shape[1] == 0:
        return matrix.copy()

    parent_map = load_parent_map(key_file=key_file)
    if not parent_map:
        return matrix.copy()

    # Group existing gene columns by their parent_node_id
    family_to_genes: Dict[str, List[str]] = {}
    for gene in matrix.columns:
        gene_str = str(gene).strip()
        parent = parent_map.get(gene_str, "")
        if not parent or parent.upper() in ROOT_PARENTS:
            logger.debug(
                "No family parent_node_id for gene '%s' (parent='%s')", gene_str, parent
            )
            continue
        family_to_genes.setdefault(parent, []).append(gene_str)

    if not family_to_genes:
        return matrix.copy()

    hierarchy_cols: Dict[str, List[object]] = {}
    samples = list(matrix.index)

    for family in sorted(family_to_genes):
        genes = family_to_genes[family]
        fam_values: List[object] = []
        fam_genes_list: List[str] = []
        fam_counts: List[int] = []

        for sample in samples:
            present_genes: List[str] = []
            present_nums: List[float] = []

            for g in genes:
                cell = matrix.at[sample, g]
                if _is_gene_present(cell, matrix_value):
                    present_genes.append(g)
                    present_nums.append(_numeric_value(cell, matrix_value))

            count = len(present_genes)
            fam_counts.append(count)
            fam_genes_list.append(gene_sep.join(present_genes))

            if matrix_value == "detected":
                fam_values.append("Detected" if count > 0 else "Not Detected")
            elif matrix_value == "binary":
                fam_values.append(1 if count > 0 else 0)
            elif matrix_value == "count":
                fam_values.append(count)
            elif matrix_value in {"identity", "coverage"}:
                fam_values.append(max(present_nums) if present_nums else 0.0)
            else:
                fam_values.append("Detected" if count > 0 else "Not Detected")

        hierarchy_cols[family] = fam_values
        hierarchy_cols[f"{family}_genes"] = fam_genes_list
        if include_count_col and matrix_value != "count":
            hierarchy_cols[f"{family}_count"] = fam_counts

    hierarchy_df = pd.DataFrame(hierarchy_cols, index=matrix.index)
    if include_gene_matrix:
        return pd.concat([matrix, hierarchy_df], axis=1)
    return hierarchy_df
