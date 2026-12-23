from __future__ import annotations

import logging
from typing import List

import pandas as pd

logger = logging.getLogger(__name__)


def combine_matrices(
    frames: List[pd.DataFrame],
    matrix_value: str = "detected",
) -> pd.DataFrame:
    """Row-concatenate pivoted sample x gene DataFrames and normalize missing cells."""
    non_empty = [
        f for f in frames if f is not None and not (f.empty and len(f.index) == 0)
    ]
    if not non_empty:
        return pd.DataFrame(index=pd.Index([], name="Sample"))

    if len(non_empty) == 1:
        combined = non_empty[0].copy()
    else:
        for i in range(len(non_empty) - 1):
            overlap = non_empty[i].index.intersection(non_empty[i + 1].index)
            if len(overlap) > 0:
                logger.warning(
                    "Overlapping sample IDs across matrices (%d): %s",
                    len(overlap),
                    ", ".join(map(str, overlap[:5])),
                )
        combined = pd.concat(non_empty, axis=0)

    if combined.shape[1] == 0:
        combined.index.name = "Sample"
        return combined

    if matrix_value == "detected":
        combined = combined.fillna("Not Detected").infer_objects(copy=False)
    elif matrix_value in {"binary", "count"}:
        combined = combined.fillna(0)
        combined = combined.apply(pd.to_numeric, errors="coerce").fillna(0).astype(int)
    elif matrix_value in {"identity", "coverage"}:
        combined = combined.fillna(0.0)
        combined = combined.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    else:
        raise ValueError(f"Unsupported matrix_value: '{matrix_value}'")

    combined.index.name = "Sample"
    combined = combined.reindex(sorted(combined.columns), axis=1)
    return combined
