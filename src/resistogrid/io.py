from __future__ import annotations

import logging
from pathlib import Path
from typing import Union

import pandas as pd

logger = logging.getLogger(__name__)


def export_matrix(matrix: pd.DataFrame, output_path: Union[Path, str]) -> Path:
    """Write the processed matrix to disk.

    Uses comma separation for .csv and tab separation for all other extensions.
    """
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    sep = "," if out.suffix.lower() == ".csv" else "\t"
    index_label = matrix.index.name or "Sample"
    matrix.to_csv(out, sep=sep, index=True, index_label=index_label)

    logger.info(
        "Wrote matrix (%d sample(s) x %d column(s)) to: %s",
        len(matrix.index),
        len(matrix.columns),
        out,
    )
    return out
