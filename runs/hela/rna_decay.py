"""Conditional HeLa mRNA loss scenarios, separate from transcript ownership.

Arango WT BRIC estimates are apparent rates. Treating loss as intrinsic
requires assumptions about total RNA per cell and source growth. The
Hochstoeger WT transfer is documented in calibration/hela/data/rna_decay.
The optional 0.86 weight was fitted after release and is exploratory.
"""

import csv
from functools import lru_cache
import gzip
import math
from pathlib import Path

from runs.hela.turnover import GROWTH_H_INV

FROZEN = Path(__file__).resolve().parents[2] / "calibration/hela/frozen/rna_decay"
EXPLORATORY_WEIGHT = 0.86
MEDIAN_APPARENT_H_INV = 0.21504701937272527


@lru_cache(maxsize=1)
def _rates():
    with gzip.open(FROZEN / "forecast.csv.gz", "rt", newline="") as f:
        return {r["gene_symbol"]: r for r in csv.DictReader(f)}


def conditional_intrinsic_loss(
    gene, source_growth_h_inv=GROWTH_H_INV, gene_weight=1.0, capped="exclude"
):
    """Return conditional intrinsic loss in h^-1, or None for unknown/censored.

    Assumes steady total RNA per cell in the source. Subtract source growth
    once. A zero floor is a scenario constraint. With capped='bound', a
    censored rate is used as its upper bound. With capped='median', use the
    source median instead. gene_weight=1 retains the measured source rate.
    EXPLORATORY_WEIGHT is a post-release, within-study fitted alternative.
    """
    if not (
        math.isfinite(source_growth_h_inv)
        and source_growth_h_inv >= 0
        and math.isfinite(gene_weight)
        and 0 <= gene_weight <= 1
        and capped in ("exclude", "bound", "median")
    ):
        raise ValueError("Invalid growth, weight or censoring policy")
    row = _rates().get(gene)
    if row is None:
        return None
    if row["capped"] == "1":
        if capped == "exclude":
            return None
        apparent = (
            float(row["predicted_apparent_h_inv"]) if capped == "bound" else MEDIAN_APPARENT_H_INV
        )
    else:
        apparent = float(row["predicted_apparent_h_inv"])
    apparent = MEDIAN_APPARENT_H_INV * (apparent / MEDIAN_APPARENT_H_INV) ** gene_weight
    return max(0.0, apparent - source_growth_h_inv)


def replacement_h_inv(gene, model_growth_h_inv=GROWTH_H_INV, **source_scenario):
    """Balanced per-template replacement rate, with model growth added once."""
    if not math.isfinite(model_growth_h_inv) or model_growth_h_inv < 0:
        raise ValueError("Model growth must be nonnegative")
    loss = conditional_intrinsic_loss(gene, **source_scenario)
    return None if loss is None else loss + model_growth_h_inv
