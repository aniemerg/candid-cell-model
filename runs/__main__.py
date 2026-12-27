"""``python -m runs`` is ``python -m cellmodel`` with the edition's examples on the path."""

from __future__ import annotations

import sys

import runs  # noqa: F401  (puts the edition's examples on the path)
from cellmodel.__main__ import main

if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
