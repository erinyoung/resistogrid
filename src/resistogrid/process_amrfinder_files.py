from __future__ import annotations

import logging
import re
from argparse import Namespace
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple, Union

import pandas as pd

logger = logging.getLogger(__name__)

COLUMN_ALIASES = {
    "Element symbol": "gene",
    "Gene symbol": "gene",
    "Element name": "element_name",
    "Sequence name": "element_name",
    "Type": "element_type",
    "Element type": "element_type",
    "Subtype": "element_subtype",
    "Element subtype": "element_subtype",
    "% Coverage of reference": "coverage",
    "% Coverage of reference sequence": "coverage",
    "% Identity to reference": "identity",
    "% Identity to reference sequence": "identity",
    "Scope": "scope",
    "Method": "method",
    "Target length": "target_length",
    "Reference sequence length": "ref_length",
    "Alignment length": "aln_length",
    "Class": "class_name",
    "Subclass": "subclass_name",
}

OUTPUT_COLUMNS = [
    "sample",
    "gene",
    "element_name",
    "element_type",
    "element_subtype",
    "scope",
    "method",
    "identity",
    "coverage",
    "source_file",
]


def _infer_sample_from_path(file_path: Path) -> str:
    stem = file_path.stem
    return re.sub(r"_amrfinder$", "", stem, flags=re.IGNORECASE)


def _normalize_str_filter(
    values: Optional[Union[str, Sequence[str]]],
) -> Optional[set[str]]:
    if not values:
        return None
    if isinstance(values, str):
        values = [values]
    cleaned = {str(v).strip().upper() for v in values if str(v).strip()}
    return cleaned or None


def _apply_numeric_min_filter(
    df: pd.DataFrame,
    col: str,
    threshold: Optional[float],
    label: str,
) -> pd.DataFrame:
    if threshold is None or df.empty or col not in df.columns:
        return df
    numeric = pd.to_numeric(df[col], errors="coerce")
    before = len(df)
    filtered = df[numeric >= threshold]
    logger.debug(
        "Filter %s >= %s: %d -> %d rows", label, threshold, before, len(filtered)
    )
    return filtered


def read_amrfinder_file(file_path: Path) -> pd.DataFrame:
    """Read and normalize a single AMRFinder / AMRFinderPlus TSV/CSV file."""
    sep = "," if file_path.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(file_path, sep=sep, dtype=str, encoding="utf-8-sig")

    if df.empty:
        sample_id = _infer_sample_from_path(file_path)
        logger.warning(
            "AMRFinder file is empty: %s (sample=%s)", file_path, sample_id
        )
        return pd.DataFrame(columns=OUTPUT_COLUMNS)

    df = df.rename(
        columns={k: v for k, v in COLUMN_ALIASES.items() if k in df.columns}
    )

    fallback_sample = _infer_sample_from_path(file_path)
    if "Name" in df.columns:
        name_series = df["Name"].fillna("").astype(str).str.strip()
        df["sample"] = name_series.where(name_series != "", fallback_sample)
    else:
        df["sample"] = fallback_sample

    for col in (
        "element_type",
        "element_subtype",
        "scope",
        "method",
        "gene",
        "element_name",
    ):
        if col not in df.columns:
            df[col] = ""
        else:
            df[col] = df[col].fillna("").astype(str).str.strip()

    for num_col in (
        "identity",
        "coverage",
        "target_length",
        "ref_length",
        "aln_length",
    ):
        if num_col in df.columns:
            df[num_col] = pd.to_numeric(df[num_col], errors="coerce")

    df["source_file"] = file_path.name

    keep_cols = [
        c
        for c in OUTPUT_COLUMNS + ["target_length", "ref_length", "aln_length"]
        if c in df.columns
    ]
    return df[keep_cols]


def filter_amrfinder_df(df: pd.DataFrame, parsed_args: Namespace) -> pd.DataFrame:
    """Apply shared and AMRFinder-specific CLI filters to a normalized DataFrame."""
    if df.empty:
        return df

    filtered = df.copy()

    gene_filters = getattr(parsed_args, "gene_filter", None)
    if gene_filters:
        if isinstance(gene_filters, str):
            gene_filters = [gene_filters]
        terms = [str(g).strip() for g in gene_filters if str(g).strip()]
        if terms:
            pattern = "|".join(re.escape(t) for t in terms)
            before = len(filtered)
            sym_match = filtered["gene"].str.contains(
                pattern, case=False, na=False, regex=True
            )
            name_match = filtered["element_name"].str.contains(
                pattern, case=False, na=False, regex=True
            )
            filtered = filtered[sym_match | name_match]
            logger.debug(
                "Filter gene_filter %s: %d -> %d rows", terms, before, len(filtered)
            )

    element_types = _normalize_str_filter(
        getattr(parsed_args, "element_type", None)
    )
    if element_types:
        type_match = filtered["element_type"].str.upper().isin(element_types)
        subtype_match = filtered["element_subtype"].str.upper().isin(element_types)
        before = len(filtered)
        filtered = filtered[type_match | subtype_match]
        logger.debug(
            "Filter element_type/subtype %s: %d -> %d rows",
            sorted(element_types),
            before,
            len(filtered),
        )

    scope = getattr(parsed_args, "scope", None)
    if scope:
        before = len(filtered)
        filtered = filtered[filtered["scope"].str.lower() == str(scope).lower()]
        logger.debug("Filter scope=%s: %d -> %d rows", scope, before, len(filtered))

    methods = _normalize_str_filter(getattr(parsed_args, "method", None))
    if methods:
        before = len(filtered)
        filtered = filtered[filtered["method"].str.upper().isin(methods)]
        logger.debug(
            "Filter method %s: %d -> %d rows", sorted(methods), before, len(filtered)
        )

    filtered = _apply_numeric_min_filter(
        filtered,
        "target_length",
        getattr(parsed_args, "min_target_len", None),
        "min_target_len",
    )
    filtered = _apply_numeric_min_filter(
        filtered,
        "ref_length",
        getattr(parsed_args, "min_ref_len", None),
        "min_ref_len",
    )
    filtered = _apply_numeric_min_filter(
        filtered, "coverage", getattr(parsed_args, "min_cov", None), "min_cov"
    )
    filtered = _apply_numeric_min_filter(
        filtered, "identity", getattr(parsed_args, "min_ident", None), "min_ident"
    )
    filtered = _apply_numeric_min_filter(
        filtered,
        "aln_length",
        getattr(parsed_args, "min_aln_len", None),
        "min_aln_len",
    )

    drop_cols = [
        c
        for c in ("target_length", "ref_length", "aln_length")
        if c in filtered.columns
    ]
    if drop_cols:
        filtered = filtered.drop(columns=drop_cols)

    return filtered.reset_index(drop=True)


def pivot_amrfinder_matrix(
    df: pd.DataFrame,
    samples: Sequence[str],
    matrix_value: str = "detected",
) -> pd.DataFrame:
    """Pivot filtered AMRFinder hits into a sample x gene matrix."""
    fill_default: object = "Not Detected" if matrix_value == "detected" else 0

    if df.empty:
        return pd.DataFrame(index=pd.Index(list(dict.fromkeys(samples)), name="Sample"))

    working = df[df["gene"].astype(str).str.strip() != ""].copy()

    if working.empty:
        return pd.DataFrame(index=pd.Index(list(dict.fromkeys(samples)), name="Sample"))

    if matrix_value == "detected":
        matrix = working.assign(_val="Detected").pivot_table(
            index="sample",
            columns="gene",
            values="_val",
            aggfunc="first",
            fill_value="Not Detected",
        )
    elif matrix_value == "binary":
        matrix = (
            working.assign(_val=1)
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
            working.assign(_val=1)
            .pivot_table(
                index="sample",
                columns="gene",
                values="_val",
                aggfunc="sum",
                fill_value=0,
            )
            .astype(int)
        )
    elif matrix_value in {"identity", "coverage"}:
        matrix = working.pivot_table(
            index="sample",
            columns="gene",
            values=matrix_value,
            aggfunc="max",
            fill_value=0.0,
        )
    else:
        raise ValueError(f"Unsupported --matrix-value: '{matrix_value}'")

    ordered_samples = list(dict.fromkeys(list(samples) + list(matrix.index)))
    matrix = matrix.reindex(ordered_samples, fill_value=fill_default)
    matrix.index.name = "Sample"
    matrix = matrix.reindex(sorted(matrix.columns), axis=1)
    return matrix


def process_amrfinder_files(
    files: Iterable[Union[Path, Tuple[Path, str]]],
    parsed_args: Namespace,
) -> pd.DataFrame:
    """Read, filter, and pivot AMRFinder / AMRFinderPlus files into a sample x gene matrix."""
    frames: List[pd.DataFrame] = []
    discovered_samples: List[str] = []

    for item in files:
        file_path, ftype = item if isinstance(item, tuple) else (item, "amrfinder")
        file_path = Path(file_path)
        logger.info(f"Processing {ftype} file: {file_path}")

        df = read_amrfinder_file(file_path)
        if not df.empty:
            for s in df["sample"].dropna().astype(str):
                if s not in discovered_samples:
                    discovered_samples.append(s)
        else:
            fallback = _infer_sample_from_path(file_path)
            if fallback not in discovered_samples:
                discovered_samples.append(fallback)

        filtered = filter_amrfinder_df(df, parsed_args)
        frames.append(filtered)

    if frames:
        combined = pd.concat(frames, ignore_index=True)
        for col in OUTPUT_COLUMNS:
            if col not in combined.columns:
                combined[col] = pd.NA
        combined = combined[OUTPUT_COLUMNS]
    else:
        combined = pd.DataFrame(columns=OUTPUT_COLUMNS)

    matrix_value = getattr(parsed_args, "matrix_value", "detected")
    return pivot_amrfinder_matrix(
        df=combined,
        samples=discovered_samples,
        matrix_value=matrix_value,
    )