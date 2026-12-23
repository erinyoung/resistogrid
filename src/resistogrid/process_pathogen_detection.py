from __future__ import annotations

import logging
import re
from argparse import Namespace
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

import pandas as pd

logger = logging.getLogger(__name__)

GENOTYPE_KEY_TO_COLUMN: Dict[str, str] = {
    "amr": "AMR genotypes",
    "amr-core": "AMR genotypes core",
    "virulence": "Virulence genotypes",
    "stress": "Stress genotypes",
}

DEFAULT_ID_FALLBACK_ORDER = (
    "Isolate identifiers",
    "BioSample",
    "Assembly",
    "Isolate",
    "Strain",
)


def _resolve_genotype_columns(
    requested: Optional[Sequence[str]],
    available_columns: Iterable[str],
) -> List[str]:
    """Resolve and deduplicate --pd-genotypes choices against a file's columns."""
    col_lookup = {c.strip().lower(): c for c in available_columns}

    if not requested:
        keys = ["amr"]
    else:
        keys = [str(k).strip().lower() for k in requested if str(k).strip()]

    expanded_keys: List[str] = []
    for k in keys:
        if k == "all":
            expanded_keys.extend(["amr", "virulence", "stress"])
        else:
            expanded_keys.append(k)

    # Deduplicate while preserving order
    seen_cols: Set[str] = set()
    resolved: List[str] = []
    for key in expanded_keys:
        target = GENOTYPE_KEY_TO_COLUMN.get(key, key)
        actual = col_lookup.get(target.lower())
        if actual and actual not in seen_cols:
            seen_cols.add(actual)
            resolved.append(actual)

    return resolved


def _clean_sample_id(raw_value: str) -> str:
    """Normalize PD sample identifiers (e.g., '2026CK-01157,\"SRS31696256\"' -> '2026CK-01157')."""
    val = str(raw_value).strip()
    if not val or val.lower() == "nan":
        return ""
    primary = val.split(",", 1)[0].strip().strip('"').strip("'")
    return primary


def _select_id_column(df: pd.DataFrame, preferred_col: Optional[str]) -> Optional[str]:
    """Pick the sample ID column using --pd-id-col if present, else fallback order."""
    col_lookup = {c.strip().lower(): c for c in df.columns}

    if preferred_col:
        actual = col_lookup.get(preferred_col.strip().lower())
        if actual:
            return actual
        logger.warning(
            "Requested --pd-id-col '%s' not found; falling back to default ID columns.",
            preferred_col,
        )

    for candidate in DEFAULT_ID_FALLBACK_ORDER:
        actual = col_lookup.get(candidate.lower())
        if actual and df[actual].fillna("").astype(str).str.strip().ne("").any():
            return actual

    return None


def _parse_genotype_cell(cell: object) -> List[Tuple[str, str]]:
    """Parse 'geneA=COMPLETE,geneB=POINT' into [(gene, match_type), ...]."""
    if cell is None or (isinstance(cell, float) and pd.isna(cell)):
        return []
    text = str(cell).strip()
    if not text or text.lower() == "nan":
        return []

    hits: List[Tuple[str, str]] = []
    for raw_item in text.split(","):
        item = raw_item.strip().strip('"')
        if not item:
            continue
        if "=" in item:
            gene, match_type = item.split("=", 1)
            gene = gene.strip()
            match_type = match_type.strip().upper()
        else:
            gene = item
            match_type = ""
        if gene:
            hits.append((gene, match_type))
    return hits


def _matches_gene_filter(gene: str, terms: Sequence[str]) -> bool:
    gene_lower = gene.lower()
    return any(term.lower() in gene_lower for term in terms)


def parse_pathogen_detection_file(
    file_path: Path,
    parsed_args: Namespace,
) -> Tuple[pd.DataFrame, List[str]]:
    """Parse a single PD TSV/CSV into a long hits DataFrame and ordered sample list."""
    sep = "," if file_path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(file_path, sep=sep, dtype=str, encoding="utf-8-sig")

    if df.empty:
        logger.warning("Pathogen Detection file is empty: %s", file_path)
        return (
            pd.DataFrame(columns=["sample", "gene", "match_type", "genotype_col"]),
            [],
        )

    id_col = _select_id_column(df, getattr(parsed_args, "pd_id_col", None))
    genotype_cols = _resolve_genotype_columns(
        getattr(parsed_args, "pd_genotypes", None),
        df.columns,
    )

    if not genotype_cols:
        logger.warning(
            "No matching genotype columns found in %s for --pd-genotypes=%s",
            file_path,
            getattr(parsed_args, "pd_genotypes", None),
        )

    match_types_raw = getattr(parsed_args, "pd_match_types", None)
    allowed_matches: Optional[Set[str]] = (
        {str(m).strip().upper() for m in match_types_raw if str(m).strip()}
        if match_types_raw
        else None
    )

    gene_filters_raw = getattr(parsed_args, "gene_filter", None)
    if isinstance(gene_filters_raw, str):
        gene_filters: List[str] = (
            [gene_filters_raw.strip()] if gene_filters_raw.strip() else []
        )
    else:
        gene_filters = [
            str(g).strip() for g in (gene_filters_raw or []) if str(g).strip()
        ]

    records: List[Dict[str, str]] = []
    samples: List[str] = []

    for row_idx, row in df.iterrows():
        if id_col:
            sample_id = _clean_sample_id(row.get(id_col, ""))
        else:
            sample_id = ""
        if not sample_id:
            sample_id = f"{file_path.stem}_row{row_idx + 1}"

        if sample_id not in samples:
            samples.append(sample_id)

        for gcol in genotype_cols:
            for gene, match_type in _parse_genotype_cell(row.get(gcol)):
                if allowed_matches is not None and match_type not in allowed_matches:
                    continue
                if gene_filters and not _matches_gene_filter(gene, gene_filters):
                    continue
                records.append(
                    {
                        "sample": sample_id,
                        "gene": gene,
                        "match_type": match_type,
                        "genotype_col": gcol,
                    }
                )

    long_df = pd.DataFrame(
        records, columns=["sample", "gene", "match_type", "genotype_col"]
    )
    return long_df, samples


def pivot_pathogen_detection_matrix(
    long_df: pd.DataFrame,
    samples: Sequence[str],
    matrix_value: str = "detected",
) -> pd.DataFrame:
    """Pivot parsed PD hits into a sample x gene matrix."""
    ordered_samples = list(dict.fromkeys(samples))
    fill_default: object = "Not Detected" if matrix_value == "detected" else 0

    if long_df.empty:
        return pd.DataFrame(index=pd.Index(ordered_samples, name="Sample"))

    if matrix_value == "detected":
        matrix = long_df.assign(_val="Detected").pivot_table(
            index="sample",
            columns="gene",
            values="_val",
            aggfunc="first",
            fill_value="Not Detected",
        )
    elif matrix_value == "binary":
        matrix = (
            long_df.assign(_val=1)
            .pivot_table(
                index="sample",
                columns="gene",
                values="_val",
                aggfunc="max",
                fill_value=0,
            )
            .astype(int)
        )
    elif matrix_value == "count":
        matrix = (
            long_df.assign(_val=1)
            .pivot_table(
                index="sample",
                columns="gene",
                values="_val",
                aggfunc="sum",
                fill_value=0,
            )
            .astype(int)
        )
    else:
        raise ValueError(
            f"Unsupported --matrix-value '{matrix_value}' for Pathogen Detection files."
        )

    matrix = matrix.reindex(ordered_samples, fill_value=fill_default)
    matrix.index.name = "Sample"
    matrix = matrix.reindex(sorted(matrix.columns), axis=1)
    return matrix


def process_pathogen_detection_files(
    files: Iterable[Path],
    parsed_args: Namespace,
) -> pd.DataFrame:
    """Read, filter, and pivot one or more Pathogen Detection files into a sample x gene matrix."""
    frames: List[pd.DataFrame] = []
    all_samples: List[str] = []

    for raw_path in files:
        file_path = Path(raw_path)
        logger.info("Processing pathogen_detection file: %s", file_path)
        long_df, file_samples = parse_pathogen_detection_file(file_path, parsed_args)
        frames.append(long_df)
        for s in file_samples:
            if s not in all_samples:
                all_samples.append(s)

    combined = (
        pd.concat(frames, ignore_index=True)
        if frames
        else pd.DataFrame(columns=["sample", "gene", "match_type", "genotype_col"])
    )

    matrix_value = getattr(parsed_args, "matrix_value", "detected")
    return pivot_pathogen_detection_matrix(
        long_df=combined,
        samples=all_samples,
        matrix_value=matrix_value,
    )
