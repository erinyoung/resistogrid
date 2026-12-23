from __future__ import annotations

import logging
import urllib.request
from pathlib import Path
from typing import Optional

import pandas as pd

logger = logging.getLogger(__name__)

NCBI_DB_BASE_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/"
    "AMRFinderPlus/database/latest"
)
NCBI_HIERARCHY_URL = f"{NCBI_DB_BASE_URL}/ReferenceGeneHierarchy.txt"
NCBI_VERSION_URL = f"{NCBI_DB_BASE_URL}/version.txt"

FETCH_COLUMNS = ["node_id", "parent_node_id", "symbol", "db_version"]
CSV_COLUMNS = ["node_id", "parent_node_id", "symbol"]


def update_db(target_dir: Optional[Path] = None, timeout: int = 30) -> Path:
    """Download and save a lean local copy of NCBI's ReferenceGeneHierarchy database."""
    if target_dir is None:
        target_dir = Path(__file__).resolve().parent / "data"

    target_dir.mkdir(parents=True, exist_ok=True)
    csv_file = target_dir / "ncbi_hierarchy.csv"
    version_file = target_dir / "ncbi_version.txt"

    logger.info("Downloading latest NCBI ReferenceGeneHierarchy.txt...")

    try:
        headers = {"User-Agent": "resistogrid-maintainer"}
        req = urllib.request.Request(NCBI_HIERARCHY_URL, headers=headers)
        with urllib.request.urlopen(req, timeout=timeout) as response:
            df = pd.read_csv(
                response,
                sep="\t",
                usecols=lambda c: c in set(FETCH_COLUMNS),
                dtype=str,
                low_memory=False,
            )

        # Extract version from column if present; otherwise fetch NCBI's version.txt
        db_version: Optional[str] = None
        if "db_version" in df.columns:
            versions = df["db_version"].fillna("").str.strip()
            versions = versions[versions != ""]
            if not versions.empty:
                db_version = versions.iloc[0]

        if not db_version:
            try:
                v_req = urllib.request.Request(NCBI_VERSION_URL, headers=headers)
                with urllib.request.urlopen(v_req, timeout=timeout) as v_resp:
                    v_text = v_resp.read().decode("utf-8").strip()
                    if v_text:
                        db_version = v_text.splitlines()[0].strip()
            except Exception as v_err:
                logger.debug("Could not fetch NCBI version.txt: %s", v_err)

        if db_version:
            version_file.write_text(f"{db_version}\n", encoding="utf-8")

        out_cols = [c for c in CSV_COLUMNS if c in df.columns]
        df[out_cols].fillna("").to_csv(csv_file, index=False)

        size_kb = csv_file.stat().st_size / 1024
        ver_msg = f" (DB version: {db_version})" if db_version else ""
        logger.info(
            "Successfully updated gene hierarchy CSV (%s rows, %.1f KB)%s:\n  %s",
            f"{len(df):,}",
            size_kb,
            ver_msg,
            csv_file,
        )
        return csv_file

    except Exception as e:
        logger.error("Failed to download or process NCBI gene hierarchy: %s", e)
        raise


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    update_db()
