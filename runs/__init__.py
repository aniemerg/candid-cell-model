"""Runs of the third edition's examples on this engine.

The examples stay where the edition keeps them, in ``python-framework/examples``.
Importing this package puts that folder on the path, so the same files that
build the edition's pages are the ones executed here.

    uv run python -m runs examples.ch01_filament.cells cell_1    one run
    uv run python -m runs.tables                                 rewrite RESULTS.md
"""

from __future__ import annotations

import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
EDITION = ROOT / "interface-synthesis" / "third-edition"
EXAMPLES = ROOT / "python-framework"

if str(EXAMPLES) not in sys.path:
    sys.path.insert(0, str(EXAMPLES))
