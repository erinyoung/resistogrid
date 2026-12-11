import sys
from pathlib import Path
from typing import List
import pandas as pd


def expand_file_inputs(paths: list) -> list:
    resolved = []
    for item in paths:
        if isinstance(item, pd.DataFrame):
            resolved.append(item)
            continue
        p = Path(item)
        if p.is_dir():
            resolved.extend(
                sorted(
                    f for f in p.rglob("*")
                    if f.is_file() and f.suffix.lower() in {".tsv", ".txt", ".csv"}
                )
            )
        elif p.is_file():
            resolved.append(p)
        else:
            print(f"Warning: Input path '{p}' does not exist.", file=sys.stderr)
    return resolved


def read_tsv_raw(file_path: Path) -> pd.DataFrame:
    """Safely load a raw tab-delimited AMRFinder file into a DataFrame as strings."""
    try:
        return pd.read_csv(file_path, sep="\t", dtype=str)
    except Exception as e:
        print(f"Warning: Failed to read file '{file_path}': {e}", file=sys.stderr)
        return pd.DataFrame()


def export_matrix(matrix: pd.DataFrame, output_path: Path) -> None:
    """Write the processed matrix to disk. Uses comma separation for .csv and tab for all others."""
    output_path.parent.mkdir(parents=True, exist_ok=True)

    sep = "," if output_path.suffix.lower() == ".csv" else "\t"
    matrix.to_csv(output_path, sep=sep)