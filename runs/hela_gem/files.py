"""Deterministic, finite-machine-readable comparisons."""

import csv
import json
from pathlib import Path

import numpy as np


def write_csv(path, rows):
    rows = list(rows)
    if not rows:
        return
    keys = dict.fromkeys(k for row in rows for k in row)
    with Path(path).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(keys), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(
                {k: f"{v:.11g}" if isinstance(v, (float, np.floating)) else v for k, v in row.items()}
            )


def write_json(path, data):
    Path(path).write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
