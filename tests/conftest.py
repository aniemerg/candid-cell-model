"""Run the engine's tests by default. The cell model itself has none, by choice (see AGENTS.md).

Older tests of the cell are kept for reference. Most run the whole cell and can take
hours. Name a file to run it.
"""
from pathlib import Path

import pytest

CELL = {"test_accessibility.py", "test_acetylation.py", "test_methylation.py", "test_ezh1.py",
        "test_prc2_assembly.py", "test_prc2_sites.py"}


def pytest_ignore_collect(collection_path: Path, config: pytest.Config) -> bool | None:
    name = collection_path.name
    if name not in CELL and not name.startswith("test_shared_"):
        return None
    return None if any(name in arg for arg in config.args) else True
