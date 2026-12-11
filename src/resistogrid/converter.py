import ast
import csv
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Set, Union

import pandas as pd

from resistogrid.key import load_gene_key, resolve_family

SCHEMA_MAPPINGS: Dict[str, Dict[str, str]] = {
    "plus": {
        "sample": "Name",
        "symbol": "Gene symbol",
        "name": "Sequence name",
        "type": "Element type",
        "method": "Method",
        "target_len": "Target length",
        "ref_len": "Reference sequence length",
        "coverage": "% Coverage of reference sequence",
        "identity": "% Identity to reference sequence",
        "aln_len": "Alignment length",
    },
    "legacy": {
        "sample": "Name",
        "symbol": "Element symbol",
        "name": "Element name",
        "type": "Type",
        "method": "Method",
        "target_len": "Target length",
        "ref_len": "Reference sequence length",
        "coverage": "% Coverage of reference",
        "identity": "% Identity to reference",
        "aln_len": "Alignment length",
    },
}

AMR_GENOTYPE_CANDIDATES = ["AMR genotypes", "AMR_genotypes"]


def detect_schema(columns: List[str]) -> Dict[str, str]:
    cols_set = set(columns)
    if "Gene symbol" in cols_set:
        return SCHEMA_MAPPINGS["plus"]
    elif "Element symbol" in cols_set:
        return SCHEMA_MAPPINGS["legacy"]
    else:
        raise ValueError("Unrecognized file header schema.")


def _detect_delimiter(file_path: Path) -> str:
    try:
        with file_path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            sample = "".join(fh.readline() for _ in range(5))
        if sample:
            try:
                dialect = csv.Sniffer().sniff(sample, delimiters=["\t", ",", ";"])
                return dialect.delimiter
            except csv.Error:
                return "\t" if sample.count("\t") >= sample.count(",") else ","
    except Exception:
        pass
    return "," if file_path.suffix.lower() == ".csv" else "\t"


def _find_amr_col(df: pd.DataFrame, amr_col: Optional[str] = None) -> Optional[str]:
    if amr_col:
        if amr_col in df.columns:
            return amr_col
        raise ValueError(
            f"Specified AMR column '{amr_col}' not found. Available: {list(df.columns)}"
        )
    for cand in AMR_GENOTYPE_CANDIDATES:
        if cand in df.columns:
            return cand
    return None


def _parse_amr_genotypes_cell(raw_val: object) -> List[tuple[str, str]]:
    """Parse an AMR genotypes cell (list string or comma-separated GENE=STATUS) into (symbol, status) pairs."""
    if raw_val is None or (isinstance(raw_val, float) and pd.isna(raw_val)):
        return []
    text = str(raw_val).strip()
    if not text or text.lower() in {"nan", "none", "[]"}:
        return []

    cleaned = re.sub(r'""', '"', text)

    items: List[str] = []
    if cleaned.startswith("[") and cleaned.endswith("]"):
        try:
            parsed = ast.literal_eval(cleaned)
            if isinstance(parsed, (list, tuple, set)):
                items = [str(x).strip() for x in parsed if str(x).strip()]
            elif isinstance(parsed, str) and parsed.strip():
                items = [parsed.strip()]
        except Exception:
            inner = cleaned[1:-1]
            items = [part.strip().strip("'\"") for part in inner.split(",") if part.strip()]
    else:
        items = [part.strip().strip("'\"") for part in cleaned.split(",") if part.strip()]

    hits: List[tuple[str, str]] = []
    for entry in items:
        entry = entry.strip().strip("'\"")
        if not entry:
            continue
        if "=" in entry:
            symbol, status = entry.rsplit("=", 1)
            symbol = symbol.strip().strip("'\"")
            status = status.strip().strip("'\"")
        else:
            symbol, status = entry, ""
        if symbol:
            hits.append((symbol, status))
    return hits


def _expand_genotype_table(
    df: pd.DataFrame,
    amr_col_name: str,
    sample_col: Optional[str] = None,
) -> tuple[pd.DataFrame, Set[str]]:
    """Expand a DataFrame containing an AMR genotypes column into normalized hit rows."""
    sample_candidates = (
        [sample_col]
        if sample_col
        else [
            "BioSample",
            "BioSample Accession",
            "biosample_acc",
            "biosample",
            "Sample",
            "sample",
            "Name",
        ]
    )
    resolved_sample_col = next((c for c in sample_candidates if c and c in df.columns), None)
    if not resolved_sample_col:
        raise ValueError(
            f"Could not find a sample column in table. Available columns: {list(df.columns)}"
        )

    samples: Set[str] = set()
    expanded_rows: List[dict] = []

    for idx, row in df.iterrows():
        raw_sample = str(row.get(resolved_sample_col, "")).strip()
        sample_id = raw_sample if raw_sample else f"row_{idx}"
        samples.add(sample_id)

        for symbol, status in _parse_amr_genotypes_cell(row.get(amr_col_name, "")):
            expanded_rows.append(
                {
                    "sample": sample_id,
                    "symbol": symbol,
                    "name": symbol,
                    "type": "AMR",
                    "subtype": status,
                    "method": status,
                    "coverage": 100.0 if "COMPLETE" in status.upper() else 50.0,
                    "identity": 100.0 if "POINT" not in status.upper() else 99.0,
                }
            )

    return pd.DataFrame(expanded_rows), samples


def normalize_dataframe(
    df: pd.DataFrame,
    source_name: str = "dataframe",
    sample_col: Optional[str] = None,
    amr_col: Optional[str] = None,
) -> tuple[pd.DataFrame, Set[str]]:
    """Normalize either an AMR genotypes DataFrame or an AMRFinder DataFrame."""
    if df.empty:
        return pd.DataFrame(), {source_name}

    df = df.copy()
    df.columns = [str(c).strip() for c in df.columns]

    resolved_amr_col = _find_amr_col(df, amr_col=amr_col)
    if resolved_amr_col is not None:
        return _expand_genotype_table(
            df, amr_col_name=resolved_amr_col, sample_col=sample_col
        )

    schema = detect_schema(df.columns.tolist())
    rename_dict = {v: k for k, v in schema.items() if v in df.columns}
    df = df.rename(columns=rename_dict)

    if "sample" not in df.columns or df["sample"].dropna().empty:
        df["sample"] = source_name

    samples = set(df["sample"].dropna().astype(str).unique())

    numeric_cols = ["target_len", "ref_len", "coverage", "identity", "aln_len"]
    for col in numeric_cols:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    return df, samples


def read_and_normalize(
    source: Union[Path, str, pd.DataFrame],
    sample_col: Optional[str] = None,
    amr_col: Optional[str] = None,
) -> tuple[pd.DataFrame, Set[str]]:
    if isinstance(source, pd.DataFrame):
        return normalize_dataframe(
            source, source_name="dataframe", sample_col=sample_col, amr_col=amr_col
        )

    file_path = Path(source)
    try:
        sep = _detect_delimiter(file_path)
        df = pd.read_csv(file_path, sep=sep, dtype=str)
    except Exception as e:
        print(f"Warning: Could not read '{file_path}': {e}", file=sys.stderr)
        return pd.DataFrame(), set()

    return normalize_dataframe(
        df, source_name=file_path.stem, sample_col=sample_col, amr_col=amr_col
    )


def apply_filters(
    df: pd.DataFrame,
    gene_filter: Optional[str] = None,
    element_types: Optional[List[str]] = None,
    methods: Optional[List[str]] = None,
    min_target_len: Optional[int] = None,
    min_ref_len: Optional[int] = None,
    min_cov: Optional[float] = None,
    min_ident: Optional[float] = None,
    min_aln_len: Optional[int] = None,
) -> pd.DataFrame:
    if df.empty:
        return df

    if gene_filter:
        pattern = gene_filter.lower()
        symbol_match = df["symbol"].fillna("").str.lower().str.contains(pattern)
        name_match = (
            df["name"].fillna("").str.lower().str.contains(pattern)
            if "name" in df.columns
            else False
        )
        df = df[symbol_match | name_match]

    if element_types and "type" in df.columns:
        types_upper = {t.upper() for t in element_types}
        df = df[df["type"].fillna("").str.upper().isin(types_upper)]

    if methods and "method" in df.columns:
        methods_upper = {m.upper() for m in methods}
        df = df[df["method"].fillna("").str.upper().isin(methods_upper)]

    if min_target_len is not None and "target_len" in df.columns:
        df = df[df["target_len"] >= min_target_len]
    if min_ref_len is not None and "ref_len" in df.columns:
        df = df[df["ref_len"] >= min_ref_len]
    if min_cov is not None and "coverage" in df.columns:
        df = df[df["coverage"] >= min_cov]
    if min_ident is not None and "identity" in df.columns:
        df = df[df["identity"] >= min_ident]
    if min_aln_len is not None and "aln_len" in df.columns:
        df = df[df["aln_len"] >= min_aln_len]

    return df


def pivot_matrix(
    df: pd.DataFrame,
    all_samples: Set[str],
    matrix_value: str,
    group_by: str,
    key_map: Dict[str, str],
) -> pd.DataFrame:
    if df.empty:
        res = pd.DataFrame(index=sorted(all_samples))
        res.index.name = "Sample"
        return res

    df = df.copy()

    def _get_family(row: pd.Series) -> str:
        symbol = str(row.get("symbol", ""))
        name = str(row.get("name", "")) if "name" in row else ""
        return resolve_family(symbol, seq_name=name, key_map=key_map)

    df["family"] = df.apply(_get_family, axis=1)

    if group_by == "hierarchical":
        all_fams = sorted(df["family"].unique())
        fam_to_genes = {
            fam: sorted(df[df["family"] == fam]["symbol"].unique())
            for fam in all_fams
        }

        rows = []
        for sample in sorted(all_samples):
            sample_df = df[df["sample"] == sample]
            row = {"Sample": sample}

            for fam in all_fams:
                fam_df = sample_df[sample_df["family"] == fam]
                matched_genes = sorted(fam_df["symbol"].unique())
                has_fam = len(matched_genes) > 0

                if matrix_value == "detected":
                    row[f"{fam}_fam"] = "Detected" if has_fam else "Not Detected"
                elif matrix_value == "binary":
                    row[f"{fam}_fam"] = 1 if has_fam else 0
                elif matrix_value == "count":
                    row[f"{fam}_fam"] = len(fam_df)
                elif matrix_value in ["identity", "coverage"]:
                    row[f"{fam}_fam"] = fam_df[matrix_value].max() if has_fam else 0.0

                row[f"{fam}_fam_elements"] = ", ".join(matched_genes)

                for gene in fam_to_genes[fam]:
                    gene_df = fam_df[fam_df["symbol"] == gene]
                    has_gene = len(gene_df) > 0

                    if matrix_value == "detected":
                        row[gene] = "Detected" if has_gene else "Not Detected"
                    elif matrix_value == "binary":
                        row[gene] = 1 if has_gene else 0
                    elif matrix_value == "count":
                        row[gene] = len(gene_df)
                    elif matrix_value in ["identity", "coverage"]:
                        row[gene] = gene_df[matrix_value].max() if has_gene else 0.0

            rows.append(row)

        res_df = pd.DataFrame(rows).set_index("Sample")
        return res_df

    df["family_symbol"] = df["family"] + "___" + df["symbol"]
    target_col = {
        "symbol": "symbol",
        "family": "family",
        "family_symbol": "family_symbol",
    }.get(group_by, "symbol")

    if matrix_value == "detected":
        matrix = df.pivot_table(
            index="sample",
            columns=target_col,
            values="identity",
            aggfunc=lambda x: "Detected" if len(x) > 0 else "Not Detected",
            fill_value="Not Detected",
        )
    elif matrix_value == "binary":
        matrix = df.pivot_table(
            index="sample",
            columns=target_col,
            values="identity",
            aggfunc=lambda x: 1 if len(x) > 0 else 0,
            fill_value=0,
        )
    elif matrix_value == "count":
        matrix = df.pivot_table(
            index="sample",
            columns=target_col,
            values="identity",
            aggfunc="count",
            fill_value=0,
        )
    elif matrix_value in ["identity", "coverage"]:
        val_col = "identity" if matrix_value == "identity" else "coverage"
        matrix = df.pivot_table(
            index="sample",
            columns=target_col,
            values=val_col,
            aggfunc="max",
            fill_value=0,
        )
    else:
        raise ValueError(f"Unsupported matrix value mode: {matrix_value}")

    fill_val = "Not Detected" if matrix_value == "detected" else 0
    matrix = matrix.reindex(sorted(all_samples), fill_value=fill_val)
    matrix.index.name = "Sample"
    return matrix


def process_amrfinder_files(
    files: List[Union[Path, str, pd.DataFrame]],
    output: Optional[Path] = None,
    matrix_value: str = "binary",
    group_by: str = "hierarchical",
    sankey_out: Optional[Path] = None,
    key_file: Optional[Path] = None,
    gene_filter: Optional[str] = None,
    element_types: Optional[List[str]] = None,
    methods: Optional[List[str]] = None,
    min_target_len: Optional[int] = None,
    min_ref_len: Optional[int] = None,
    min_cov: Optional[float] = None,
    min_ident: Optional[float] = None,
    min_aln_len: Optional[int] = None,
    sample_col: Optional[str] = None,
    amr_col: Optional[str] = None,
) -> pd.DataFrame:
    key_map = load_gene_key(key_file=key_file)
    normalized_dfs: List[pd.DataFrame] = []
    all_samples: Set[str] = set()

    for idx, item in enumerate(files):
        df, file_samples = read_and_normalize(
            item, sample_col=sample_col, amr_col=amr_col
        )
        label = Path(item).stem if isinstance(item, (Path, str)) else f"df_{idx}"
        if not file_samples:
            file_samples = {label}
        all_samples.update(file_samples)

        if not df.empty:
            filtered_df = apply_filters(
                df=df,
                gene_filter=gene_filter,
                element_types=element_types,
                methods=methods,
                min_target_len=min_target_len,
                min_ref_len=min_ref_len,
                min_cov=min_cov,
                min_ident=min_ident,
                min_aln_len=min_aln_len,
            )
            normalized_dfs.append(filtered_df)

    combined_df = (
        pd.concat(normalized_dfs, ignore_index=True)
        if normalized_dfs
        else pd.DataFrame()
    )

    if sankey_out and not combined_df.empty:
        sankey_df = combined_df[["sample", "symbol"]].drop_duplicates().copy()
        if "name" in combined_df.columns:
            sankey_df["name"] = combined_df["name"]

        sankey_df["family"] = sankey_df.apply(
            lambda r: resolve_family(
                r["symbol"], seq_name=r.get("name", ""), key_map=key_map
            ),
            axis=1,
        )
        sankey_df = sankey_df[["sample", "family", "symbol"]].rename(
            columns={"sample": "Source", "family": "Family", "symbol": "Target"}
        )
        sankey_out.parent.mkdir(parents=True, exist_ok=True)
        sankey_df.to_csv(sankey_out, sep="\t", index=False)
        print(f"Sankey long table written to: {sankey_out}")

    matrix = pivot_matrix(combined_df, all_samples, matrix_value, group_by, key_map)
    if output is not None:
        output.parent.mkdir(parents=True, exist_ok=True)
        sep = "," if str(output).lower().endswith(".csv") else "\t"
        matrix.to_csv(output, sep=sep)
    return matrix
