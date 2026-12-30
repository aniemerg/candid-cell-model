"""Conditional expression program for a sustained 21% to 1% O2 switch.

GSE186370 (PMID 35258521), normalized group means of three control
siRNA HeLa replicates in DMEM + 10% FBS + 2 mM glutamine at 0 and 24 h.
See calibration/hela/data/hypoxia. Relative RNA is the measured input.
The step in effective transcription, lack of a global RNA change, fixed
decay, and sustained response after 24 h are hypotheses. No direct change
to catalytic activity or to enzyme abundance is imposed. These data do
not establish an oxygen dose-response curve or HIF dependence of each gene.
"""

import csv
from dataclasses import replace
from functools import lru_cache
from math import exp

from .context import INPUTS

GLYCOLYSIS = (
    "SLC2A1",
    "HK1",
    "HK2",
    "PFKP",
    "GAPDH",
    "PGK1",
    "PKM",
    "LDHA",
    "LDHB",
    "SLC16A1",
    "SLC16A3",
    "BSG",
)
BATH = 0.2 / 21.0  # mM, linear scaling from nominal 21% culture, not an intracellular measurement


@lru_cache(maxsize=1)
def panel():
    file = INPUTS.parent / "data" / "hypoxia" / "rna_24h.csv"
    with file.open(newline="") as f:
        return {r["gene"]: r for r in csv.DictReader(f) if r["eligible"] == "1"}


def response(cell, condition, *, targets=None, key="fold", power=1.0, invert=True):
    """Scale transcription of individual genes once at the oxygen switch.

    For unit baseline and first-order loss k (including growth), m(t) =
    exp(-kt) + b (1-exp(-kt)). At fixed growth invert for b from m(24).
    Actual growth and initiation in the coupled model can subsequently
    change, so protein and cell trajectories remain predictions.
    """
    if not 0 <= power <= 1 or key not in ("fold", "minimum", "maximum"):
        raise ValueError("Choose a measured fold and a retained log response from 0 to 1")
    factors = dict(condition.transcription)
    for gene, r in panel().items():
        if targets is not None and gene not in targets:
            continue
        if gene not in cell.indices:
            raise ValueError("The full low-oxygen program requires the extended protein stocks")
        k = cell.program.messages.birth_per_reference_h[cell.indices[gene]]
        memory = exp(-24.0 * k) if invert else 0.0
        ratio = float(r[key]) ** power
        factor = max(0.0, (ratio - memory) / (1.0 - memory))
        factors[gene] = factor * factors.get(gene, 1.0)
    return replace(condition, transcription=tuple(factors.items()))
