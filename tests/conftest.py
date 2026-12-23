from pathlib import Path
from typing import List
import pytest


@pytest.fixture
def test_data_dir() -> Path:
    return Path(__file__).parent / "data"


@pytest.fixture
def amrfinder_plus_file(test_data_dir: Path) -> Path:
    return test_data_dir / "amrfinder" / "amrfinder_plus.tsv"


@pytest.fixture
def amrfinder_legacy_file(test_data_dir: Path) -> Path:
    return test_data_dir / "amrfinder" / "amrfinder_legacy.tsv"


@pytest.fixture
def pd_isolates_file(test_data_dir: Path) -> Path:
    return test_data_dir / "pd" / "isolates.tsv"


@pytest.fixture
def amrfinder_batch_files(test_data_dir: Path) -> List[Path]:
    files = sorted((test_data_dir / "amrfinder").glob("*_amrfinder.txt"))
    assert len(files) == 4, f"Expected 4 AMRFinder files, found {len(files)}"
    return files


@pytest.fixture
def hierarchy_csv(tmp_path: Path) -> Path:
    """Small deterministic hierarchy table for unit tests."""
    p = tmp_path / "ncbi_hierarchy.csv"
    p.write_text(
        "node_id,parent_node_id,symbol\n"
        "blaTEM-1,blaTEM,blaTEM-1\n"
        "blaTEM,BETA-LACTAM,blaTEM\n"
        "blaOXA-181,blaOXA-48,blaOXA-181\n"
        "blaOXA-48,CARBAPENEM,blaOXA-48\n"
        "blaCTX-M-15,blaCTX-M,blaCTX-M-15\n"
        "blaCTX-M,AMR,blaCTX-M\n"
        "tet(M),TETRACYCLINE,tet(M)\n",
        encoding="utf-8",
    )
    return p
