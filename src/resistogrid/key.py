from __future__ import annotations

import json
import re
import sys
import urllib.request
from dataclasses import dataclass, field
from importlib.resources import files
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set

import pandas as pd

NCBI_HIERARCHY_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/"
    "AMRFinderPlus/database/latest/ReferenceGeneHierarchy.txt"
)
FETCH_COLUMNS = ["node_id", "parent_node_id", "symbol", "db_version"]
CSV_COLUMNS = ["node_id", "parent_node_id", "symbol"]
ROOT_NODES = {"", "ALL", "AMR", "STRESS", "VIRULENCE", "ROOT"}


def _strip_fam_suffix(value: str) -> str:
    return value[:-4] if value.endswith("_fam") else value


@dataclass
class HierarchyIndex:
    """Graph-backed hierarchy index for resolving grid column names."""

    parent_by_node: Dict[str, str] = field(default_factory=dict)
    symbol_by_node: Dict[str, str] = field(default_factory=dict)
    nodes_by_symbol: Dict[str, List[str]] = field(default_factory=dict)
    legacy_symbol_to_family: Dict[str, str] = field(default_factory=dict)

    @classmethod
    def from_dataframe(cls, df: pd.DataFrame) -> "HierarchyIndex":
        idx = cls()
        if df.empty:
            return idx

        clean = df.fillna("")
        for row in clean.to_dict(orient="records"):
            node_id = str(row.get("node_id", "")).strip()
            parent_id = str(row.get("parent_node_id", "")).strip()
            symbol = str(row.get("symbol", "")).strip() or node_id
            if not node_id:
                continue

            idx.parent_by_node[node_id] = parent_id
            idx.symbol_by_node[node_id] = symbol
            idx.nodes_by_symbol.setdefault(symbol, []).append(node_id)

            stripped = _strip_fam_suffix(node_id)
            if stripped and stripped != symbol:
                idx.nodes_by_symbol.setdefault(stripped, []).append(node_id)

        return idx

    def lineage_for_node(self, node_id: str) -> List[str]:
        """Return ordered lineage from most-specific symbol up to top family/root."""
        lineage: List[str] = []
        curr = node_id
        visited: Set[str] = set()

        while curr and curr not in visited and curr in self.parent_by_node:
            visited.add(curr)
            sym = _strip_fam_suffix(self.symbol_by_node.get(curr, curr))
            if sym and (not lineage or lineage[-1] != sym):
                lineage.append(sym)

            if curr.endswith("_fam") and len(lineage) > 1:
                break

            parent = self.parent_by_node.get(curr, "")
            if not parent or parent in ROOT_NODES:
                break
            curr = parent

        return lineage

    def column_lineage(self, column_name: str, seq_name: str = "") -> List[str]:
        """Resolve a single grid column name to its hierarchy chain."""
        col = str(column_name).strip()
        if not col:
            return []

        lookup_sym = col.split("___", 1)[-1]
        candidate_nodes = list(self.nodes_by_symbol.get(lookup_sym, []))

        if not candidate_nodes and lookup_sym in self.legacy_symbol_to_family:
            fam = self.legacy_symbol_to_family[lookup_sym]
            return [lookup_sym, fam] if fam != lookup_sym else [lookup_sym]

        if not candidate_nodes:
            fam = fallback_family(lookup_sym, seq_name=seq_name)
            return [lookup_sym, fam] if fam != lookup_sym else [lookup_sym]

        best_lineage: List[str] = [lookup_sym]
        for nid in candidate_nodes:
            chain = self.lineage_for_node(nid)
            if len(chain) > len(best_lineage):
                best_lineage = chain
        return best_lineage

    def family_for_column(self, column_name: str, seq_name: str = "") -> str:
        chain = self.column_lineage(column_name, seq_name=seq_name)
        return chain[-1] if chain else str(column_name).strip()

    def map_columns(
        self,
        columns: Iterable[str],
        seq_names: Optional[Dict[str, str]] = None,
    ) -> Dict[str, List[str]]:
        """Map every grid column name to its hierarchy lineage."""
        seq_names = seq_names or {}
        return {
            col: self.column_lineage(col, seq_name=seq_names.get(col, ""))
            for col in columns
        }


def fallback_family(gene_symbol: str, seq_name: str = "") -> str:
    symbol = str(gene_symbol).strip() if gene_symbol else ""
    seq = str(seq_name).strip() if seq_name and str(seq_name) != "nan" else ""

    if seq and (symbol.lower().startswith("bla") or "beta-lactamase" in seq.lower()):
        match = re.search(r"([A-Za-z0-9_\-\(\)\'\"]+)\s+family", seq, re.IGNORECASE)
        if match:
            fam = match.group(1).strip()
            if symbol.lower().startswith("bla") and not fam.lower().startswith("bla"):
                fam = "bla" + fam
            elif fam.lower().startswith("bla") and fam[:3] != "bla":
                fam = "bla" + fam[3:]
            return fam

    stripped = re.sub(r"[-_]\d+.*$", "", symbol)
    return stripped or symbol


def update_gene_key(target_dir: Optional[Path] = None) -> Path:
    if target_dir is None:
        target_dir = Path(__file__).resolve().parent / "data"

    target_dir.mkdir(parents=True, exist_ok=True)
    csv_file = target_dir / "ncbi_hierarchy.csv"
    version_file = target_dir / "ncbi_version.txt"

    print("Downloading latest NCBI ReferenceGeneHierarchy.txt...", file=sys.stderr)

    try:
        req = urllib.request.Request(
            NCBI_HIERARCHY_URL,
            headers={"User-Agent": "resistogrid-maintainer"},
        )
        with urllib.request.urlopen(req) as response:
            df = pd.read_csv(
                response,
                sep="\t",
                usecols=lambda c: c in set(FETCH_COLUMNS),
                dtype=str,
                low_memory=False,
            )

        if "db_version" in df.columns:
            versions = df["db_version"].fillna("").str.strip()
            versions = versions[versions != ""]
            if not versions.empty:
                version_file.write_text(f"{versions.iloc[0]}\n", encoding="utf-8")

        out_cols = [c for c in CSV_COLUMNS if c in df.columns]
        df[out_cols].fillna("").to_csv(csv_file, index=False)

        size_kb = csv_file.stat().st_size / 1024
        print(
            f"Successfully saved lean hierarchy ({len(df):,} rows, {size_kb:.1f} KB) to:\n"
            f"  {csv_file}",
            file=sys.stderr,
        )
        return csv_file

    except Exception as e:
        print(
            f"Error: Failed to download or process NCBI gene hierarchy: {e}",
            file=sys.stderr,
        )
        raise


def load_hierarchy_index(key_file: Optional[Path] = None) -> HierarchyIndex:
    """Load the gene hierarchy CSV (or legacy JSON) into a HierarchyIndex."""
    path_to_load: Optional[Path] = None

    if key_file is not None:
        if key_file.is_file():
            path_to_load = key_file
        else:
            print(
                f"Warning: Specified key file '{key_file}' not found. "
                "Falling back to default package data.",
                file=sys.stderr,
            )

    if path_to_load is None:
        try:
            pkg_data = files("resistogrid.data").joinpath("ncbi_hierarchy.csv")
            if pkg_data.is_file():
                path_to_load = Path(str(pkg_data))
        except Exception:
            pass

    if path_to_load is None:
        local_default = Path(__file__).resolve().parent / "data" / "ncbi_hierarchy.csv"
        if local_default.is_file():
            path_to_load = local_default

    if path_to_load is not None:
        try:
            if path_to_load.suffix.lower() == ".json":
                data = json.loads(path_to_load.read_text(encoding="utf-8"))
                legacy = data.get("gene_to_family", data)
                return HierarchyIndex(legacy_symbol_to_family=dict(legacy))

            df = pd.read_csv(path_to_load, dtype=str)
            return HierarchyIndex.from_dataframe(df)
        except Exception as e:
            print(
                f"Warning: Could not load gene family key from '{path_to_load}': {e}",
                file=sys.stderr,
            )

    print(
        "Warning: Could not load gene family key. "
        "Using Sequence Name / regex fallback logic.",
        file=sys.stderr,
    )
    return HierarchyIndex()


def load_gene_key(key_file: Optional[Path] = None) -> Dict[str, str]:
    """Compatibility wrapper returning symbol -> family from HierarchyIndex."""
    idx = load_hierarchy_index(key_file=key_file)
    mapping = dict(idx.legacy_symbol_to_family)
    for sym in idx.nodes_by_symbol:
        fam = idx.family_for_column(sym)
        if fam and fam != sym:
            mapping[sym] = fam
    return mapping


def resolve_family(
    gene_symbol: str,
    seq_name: str = "",
    key_map: Optional[Dict[str, str]] = None,
    hierarchy: Optional[HierarchyIndex] = None,
) -> str:
    """Resolve a gene symbol or column name to its family symbol."""
    symbol = str(gene_symbol).strip() if gene_symbol else ""
    if hierarchy is not None:
        return hierarchy.family_for_column(symbol, seq_name=seq_name)
    if key_map and symbol in key_map:
        return key_map[symbol]
    return fallback_family(symbol, seq_name=seq_name)
