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
from math import exp, expm1, isfinite

from .context import INPUTS

UPPER = ("SLC2A1", "HK1", "HK2")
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
# GSE186370, 1 h and 24 h control siRNA in calibration/hela/onset.py.
# An empirical shared response time (h). Gas delivery and cell signaling
# are not identifiable separately. The instantaneous step remains available.
ONSET_H = 0.70
BATH = 0.2 / 21.0  # mM, linear scaling from nominal 21% culture, not an intracellular measurement


@lru_cache(maxsize=1)
def panel():
    file = INPUTS.parent / "data" / "hypoxia" / "rna_24h.csv"
    with file.open(newline="") as f:
        return {r["gene"]: r for r in csv.DictReader(f) if r["eligible"] == "1"}


def extent(k, t, tau=0.0):
    """Fraction of eventual mRNA change after first-order induction and loss.

    dm/dt = k (1 + (b - 1)(1 - exp(-t/tau)) - m), m(0) = 1.
    At zero tau this is the original step. k includes growth dilution.
    """
    if not all(isfinite(v) for v in (k, t, tau)) or k <= 0 or t < 0 or tau < 0:
        raise ValueError("Use a positive loss rate and nonnegative elapsed and response times")
    if not tau:
        return -expm1(-k * t)
    a = 1.0 / tau
    if abs(k - a) < 1e-8 * max(k, a):
        return 1.0 - (1.0 + k * t) * exp(-k * t)
    return 1.0 - (a * exp(-k * t) - k * exp(-a * t)) / (a - k)


def response(cell, condition, *, targets=None, key="fold", power=1.0, invert=True, tau=0.0):
    """Scale transcription of individual genes once at the oxygen switch.

    For unit baseline and first-order loss k (including growth), m(t) =
    exp(-kt) + b (1-exp(-kt)). At fixed growth invert for b from m(24).
    Actual growth and initiation in the coupled model can subsequently
    change, so protein and cell trajectories remain predictions.
    """
    if not 0 <= power <= 1 or key not in ("fold", "minimum", "maximum"):
        raise ValueError("Choose a measured fold and a retained log response from 0 to 1")
    if tau and condition.induction:
        raise ValueError("Use one induction clock per condition")
    factors = {} if tau else dict(condition.transcription)
    for gene, r in panel().items():
        if targets is not None and gene not in targets:
            continue
        if gene not in cell.indices:
            raise ValueError("The full low-oxygen program requires the extended protein stocks")
        k = cell.program.messages.birth_per_reference_h[cell.indices[gene]]
        memory = 1.0 - extent(k, 24.0, tau) if invert else 0.0
        ratio = float(r[key]) ** power
        factor = max(0.0, (ratio - memory) / (1.0 - memory))
        factors[gene] = factor * factors.get(gene, 1.0)
    if tau:
        return replace(condition, induction=tuple(factors.items()), induction_h=tau)
    return replace(condition, transcription=tuple(factors.items()))


def feedback(cell, condition, *, targets=GLYCOLYSIS, delay_h=0.0):
    """Use a transferred reporter waveform for the induced glycolytic panel.

    This hypothesis does not establish direct HIF binding. Retain the
    original step for decreases and genes outside the panel. Effective
    synthesis is nonnegative and uses the same mRNA owner as the step.
    """
    from . import hif

    if condition.induction:
        raise ValueError("Use one induction clock per condition")
    dynamic = {}
    other = []
    for gene, r in panel().items():
        f = float(r["fold"])
        if gene not in targets or f <= 1.0:
            other.append(gene)
            continue
        k = cell.program.messages.birth_per_reference_h[cell.indices[gene]]
        dynamic[gene] = 1.0 + (f - 1.0) / hif.extent(float(k), delay_h)
    fixed = response(cell, condition, targets=other)
    return replace(fixed, induction=tuple(dynamic.items()), induction_h=delay_h, hif_driver=True)
