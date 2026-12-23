from __future__ import annotations

import csv
import logging
from argparse import Namespace
from pathlib import Path
from typing import Iterable, List, Set, Tuple

from resistogrid.process_amrfinder_files import process_amrfinder_files
from resistogrid.process_pathogen_detection import process_pathogen_detection_files
from resistogrid.combine import combine_matrices
from resistogrid.add_heirarchy import add_hierarchy_columns
from resistogrid.create_sankey import write_sankey_tsv
from resistogrid.io import export_matrix

logger = logging.getLogger(__name__)

SUPPORTED_EXTENSIONS = {".tsv", ".csv", ".txt", ".tab"}

PD_GENOTYPE_COLUMNS = {
    "amr genotypes",
    "amr genotypes core",
    "virulence genotypes",
    "stress genotypes",
}

PD_COMPATIBLE_MATRIX_VALUES = {"detected", "binary"}


def expand_file_inputs(paths: Iterable[Path]) -> List[Path]:
    """Validate input paths and expand directories into sorted, deduplicated files."""
    raw_paths = [Path(p) for p in paths]

    missing = [p for p in raw_paths if not p.exists()]
    if missing:
        formatted = "\n  ".join(str(p) for p in missing)
        raise FileNotFoundError(
            f"The following input path(s) do not exist:\n  {formatted}"
        )

    expanded: List[Path] = []
    seen: Set[Path] = set()

    for p in raw_paths:
        if p.is_file():
            resolved = p.resolve()
            if resolved not in seen:
                seen.add(resolved)
                expanded.append(p)
        elif p.is_dir():
            for child in sorted(p.iterdir()):
                if child.is_file() and child.suffix.lower() in SUPPORTED_EXTENSIONS:
                    resolved = child.resolve()
                    if resolved not in seen:
                        seen.add(resolved)
                        expanded.append(child)

    if not expanded:
        raise ValueError("No supported input files found in provided paths.")

    return expanded


def _read_header(file_path: Path) -> List[str]:
    """Read the first non-empty header row of a TSV or CSV file."""
    with open(file_path, "r", newline="", encoding="utf-8-sig") as f:
        for line in f:
            if not line.strip():
                continue
            delimiter = "\t" if "\t" in line else ","
            return [
                col.strip() for col in next(csv.reader([line], delimiter=delimiter))
            ]
    return []


def determine_file_type(file_path: Path) -> str:
    """Determine the file format based on its header row.

    Returns one of:
      - 'amrfinder_plus'     (AMRFinderPlus v4.x+: 'Element symbol', 'Element name')
      - 'amrfinder_legacy'   (AMRFinder / v3.x: 'Gene symbol', 'Sequence name')
      - 'pathogen_detection' (NCBI Pathogen Detection export: '* genotypes' columns)
      - 'unknown'
    """
    try:
        header = _read_header(file_path)
        if not header:
            return "unknown"

        header_lower = {h.lower() for h in header}

        if "element symbol" in header_lower and "element name" in header_lower:
            return "amrfinder_plus"
        if "gene symbol" in header_lower and "sequence name" in header_lower:
            return "amrfinder_legacy"
        if header_lower & PD_GENOTYPE_COLUMNS:
            return "pathogen_detection"

        return "unknown"
    except Exception as e:
        logger.warning("Failed to read file '%s': %s", file_path, e)
        return "unknown"


def convert_files(
    files: Iterable[Path],
    parsed_args: Namespace,
) -> None:
    logger.info("Converting input files to resistogrid matrix...")

    expanded_files = expand_file_inputs(files)

    logger.info(
        "Processing %d input file(s):\n  %s",
        len(expanded_files),
        "\n  ".join(str(p) for p in expanded_files),
    )

    amrfinder_files: List[Tuple[Path, str]] = []
    pd_files: List[Path] = []
    unknown_files: List[Path] = []

    for file_path in expanded_files:
        ftype = determine_file_type(file_path)
        logger.debug(f"File: {file_path}, Type: {ftype}")
        if ftype in {"amrfinder_plus", "amrfinder_legacy"}:
            amrfinder_files.append((file_path, ftype))
        elif ftype == "pathogen_detection":
            pd_files.append(file_path)
        else:
            unknown_files.append(file_path)

    if unknown_files:
        formatted = "\n  ".join(str(p) for p in unknown_files)
        if not amrfinder_files and not pd_files:
            raise ValueError(
                f"Unrecognized file format for all input file(s):\n  {formatted}"
            )
        logger.warning("Skipping unrecognized file(s):\n  %s", formatted)

    matrix_value = getattr(parsed_args, "matrix_value", "detected")

    # Pathogen Detection files don't contain % identity or % coverage
    if pd_files and matrix_value in {"identity", "coverage"}:
        raise ValueError(
            f"--matrix-value '{matrix_value}' cannot be used with Pathogen Detection "
            "files because they lack identity/coverage columns."
        )

    # Mixed AMRFinder + Pathogen Detection runs only work for presence/absence modes
    if amrfinder_files and pd_files and matrix_value not in PD_COMPATIBLE_MATRIX_VALUES:
        allowed = ", ".join(f"'{v}'" for v in sorted(PD_COMPATIBLE_MATRIX_VALUES))
        raise ValueError(
            f"Cannot combine AMRFinder and Pathogen Detection files when "
            f"--matrix-value is '{matrix_value}'. Allowed values: {allowed}."
        )

    matrices: List[pd.DataFrame] = []

    if amrfinder_files:
        amr_df = process_amrfinder_files(amrfinder_files, parsed_args)
        logger.info(
            f"Processed {len(amr_df.index)} AMRFinder hit(s) across {len(amr_df.columns)} sample(s)."
        )
        matrices.append(amr_df)

    if pd_files:
        pd_df = process_pathogen_detection_files(pd_files, parsed_args)
        logger.debug(
            f"Built Pathogen Detection matrix with {len(pd_df.index)} sample(s) and {len(pd_df.columns)} gene column(s)."
        )
        matrices.append(pd_df)

    final_matrix = combine_matrices(matrices, matrix_value=matrix_value)

    if getattr(parsed_args, "add_hierarchy", False):
        final_matrix = add_hierarchy_columns(
            matrix=final_matrix,
            matrix_value=matrix_value,
            key_file=getattr(parsed_args, "key_file", None),
            include_count_col=getattr(parsed_args, "hierarchy_counts", False),
        )

        sankey_out = getattr(parsed_args, "sankey_out", None)

    if getattr(parsed_args, "add_hierarchy", False):
        final_matrix = add_hierarchy_columns(
            matrix=final_matrix,
            matrix_value=matrix_value,
            key_file=getattr(parsed_args, "key_file", None),
            include_count_col=getattr(parsed_args, "hierarchy_counts", False),
        )

        if sankey_out is not None:
            write_sankey_tsv(
                matrix=final_matrix,
                output_path=sankey_out,
                matrix_value=matrix_value,
                key_file=getattr(parsed_args, "key_file", None),
            )
    elif sankey_out is not None:
        logger.warning(
            "Skipping --sankey-out (%s) because -r/--add-hierarchy is not enabled.",
            sankey_out,
        )

    export_matrix(final_matrix, parsed_args.output)
