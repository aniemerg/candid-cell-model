"""Runs of the third edition's examples on this engine.

The examples are the edition's own files, kept unchanged in
``python-framework/examples``. Importing this package puts that folder on the
path, so the files that build the edition's pages are the ones executed here.

    uv run python -m runs examples.ch01_filament.cells cell_1    one run
    uv run python -m runs.tables                                 rewrite RESULTS.md
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
EDITION = ROOT / "interface-synthesis" / "third-edition"
"""The third edition's pages, if this checkout has them. Nothing here needs them.

The engine, the runs and the results page stand on the example files and on
the paper values written in :mod:`runs.tables`. With the pages present, the
tests also confirm that each paper value is printed on the page it is cited
from, and that links into the edition resolve. This is the only Python file
that names where the edition is.
"""
EXAMPLES = ROOT / "python-framework"


def edition_is_here() -> bool:
    """Whether the edition's pages are in this checkout."""
    return (EDITION / "README.md").is_file()


if str(EXAMPLES) not in sys.path:
    sys.path.insert(0, str(EXAMPLES))
