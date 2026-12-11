from pathlib import Path
from typing import List
import pytest


@pytest.fixture
def test_data_dir() -> Path:
    return Path(__file__).parent / "data"


@pytest.fixture
def amrfinder_plus_file(test_data_dir: Path) -> Path:
    return test_data_dir / "amrfinder_plus.tsv"


@pytest.fixture
def amrfinder_legacy_file(test_data_dir: Path) -> Path:
    return test_data_dir / "amrfinder_legacy.tsv"


@pytest.fixture
def pd_isolates_file(test_data_dir: Path) -> Path:
    return test_data_dir / "pd" / "isolates.tsv"


@pytest.fixture
def amrfinder_batch_files(test_data_dir: Path) -> List[Path]:
    files = sorted((test_data_dir / "amrfinder").glob("*_amrfinder.txt"))
    assert len(files) == 4, f"Expected 4 AMRFinder files, found {len(files)}"
    return files