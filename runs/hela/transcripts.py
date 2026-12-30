"""HeLa transcript scenarios. Counts are scaled relative RNA-seq estimates.

Nagaraj et al. (2011), doi:10.1038/msb.2011.81, Table S4.
Arango et al. (2018), doi:10.1016/j.cell.2018.10.030, WT BRIC-seq.
The source normalizes spike-in to a fixed total RNA mass. If total RNA per
cell is steady, the apparent loss includes dilution from population growth.
The correction and all absolute scales are assumptions.
"""
import csv
import gzip
from functools import lru_cache
import json
import math
from pathlib import Path

from runs.hela.turnover import GROWTH_H_INV

FROZEN = Path(__file__).resolve().parents[2] / "calibration/hela/frozen/transcripts"
TOTAL_MRNA = 580_000.0
ACTIVE_FRACTION = 0.5
ELONGATION_AA_S = 6.0
SOURCE_GROWTH_H_INV = GROWTH_H_INV


@lru_cache(maxsize=1)
def _stocks():
    with gzip.open(FROZEN / "stocks.csv.gz", "rt", newline="") as f:
        return {r["gene_symbol"]: r for r in csv.DictReader(f)}


def template_stock(gene, total_mrna=TOTAL_MRNA, active_fraction=ACTIVE_FRACTION,
                   growth_h_inv=GROWTH_H_INV, decay_convention="apparent"):
    """Return a per-cell template and replacement scenario, or None if unknown.

    'apparent' subtracts the borrowed source growth from apparent BRIC loss.
    'intrinsic' treats the published half-life as biochemical loss already.
    The unknown-half-life fallback uses the frozen median apparent loss.
    """
    if not (math.isfinite(total_mrna) and total_mrna >= 0
            and math.isfinite(active_fraction) and 0 <= active_fraction <= 1
            and math.isfinite(growth_h_inv) and growth_h_inv >= 0):
        raise ValueError("Invalid transcript scale, active fraction or growth rate")
    if decay_convention not in ("apparent", "intrinsic"):
        raise ValueError("Unknown decay convention")
    row = _stocks().get(gene)
    if row is None:
        return None
    copies = float(row["fraction"]) * total_mrna
    observed = float(row["loss_h_inv"])
    intrinsic = max(0.0, observed - SOURCE_GROWTH_H_INV) if decay_convention == "apparent" else observed
    return dict(gene=gene, total_templates=copies, active_templates=copies * active_fraction,
                active_fraction=active_fraction, loss_h_inv=intrinsic,
                source_loss_h_inv=observed, source_status=row["decay_status"],
                intrinsic_loss_h=copies * intrinsic, growth_replacement_h=copies * growth_h_inv,
                transcription_replacement_h=copies * (intrinsic + growth_h_inv))


def protein_load(synthesis_chains_h, aa, active_templates, elongation_aa_s=ELONGATION_AA_S):
    """Mean ribosomes required to sustain the supplied protein synthesis flux.

    Does not add a protein synthesis process. An undefined per-template ratio
    is returned when no templates are available.
    """
    if not (all(math.isfinite(x) and x >= 0 for x in (synthesis_chains_h, aa, active_templates))
            and math.isfinite(elongation_aa_s) and elongation_aa_s > 0):
        raise ValueError("Invalid protein synthesis or elongation input")
    chains_s = synthesis_chains_h / 3600
    ribosomes = chains_s * aa / elongation_aa_s
    return dict(chains_s=chains_s, required_ribosomes=ribosomes,
                chains_per_active_template_s=chains_s / active_templates if active_templates else None,
                ribosomes_per_active_template=ribosomes / active_templates if active_templates else None)
