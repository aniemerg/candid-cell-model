"""Relative RPF observation model and conditional physical feasibility.

RPF shares are library-dependent observations. This model never changes the
protein owner’s flux or creates a translation process. The length and gene
terms absorb biological differences and assay effects together.
"""
import csv
from functools import lru_cache
import gzip
import json
import math
from pathlib import Path

import numpy as np

from runs.hela.allocation import MAX_AA_S, MIN_AA_S, REFERENCE_AA_S, SPACING_AA

FROZEN = Path(__file__).resolve().parents[2] / "calibration/hela/frozen/footprints"
LENGTH_REFERENCE_AA = 300.0


@lru_cache(maxsize=1)
def _prior():
    settings = json.loads((FROZEN / "settings.json").read_text())
    with gzip.open(FROZEN / "gene_effects.csv.gz", "rt", newline="") as f:
        effects = {r["gene"]: float(r["effect_log"]) for r in csv.DictReader(f)}
    return settings["models"], effects


def log_features(row, x_center):
    """Return reference log occupancy and RNA/flux and length covariates."""
    j, aa = float(row["synthesis_chains_h"]), float(row["aa"])
    m = row.get("total_templates")
    if not (math.isfinite(j) and j >= 0 and math.isfinite(aa) and aa > 0):
        raise ValueError("Invalid protein flux or length")
    if m is not None and (not math.isfinite(float(m)) or float(m) < 0):
        raise ValueError("Invalid template amount")
    x = math.log(float(m) / j) - x_center if m is not None and float(m) > 0 and j > 0 else 0.0
    return (j * aa / (3600 * REFERENCE_AA_S), x, math.log(aa / LENGTH_REFERENCE_AA))


def shares_with_model(rows, model, effects=None):
    """Unnormalized assay weights, converted to shares on the supplied support."""
    rows = list(rows)
    if len({r["gene"] for r in rows}) != len(rows):
        raise ValueError("Gene names must be unique")
    weights = []
    for r in rows:
        n0, x, z = log_features(r, model["x_center"])
        effect = (effects or {}).get(r["gene"], 0.0)
        log_factor = model["beta"] * x + model["gamma"] * z + effect
        weights.append(n0 * math.exp(max(-100, min(100, log_factor))))
    total = sum(weights)
    return [w / total if total else 0.0 for w in weights]


def footprint_shares(rows, method="length"):
    """Predict relative CDS footprint counts on the supplied gene support.

    'reference' uses fixed-flux occupancy at 6 aa/s. 'rna' uses equal
    ribosome density per template. 'blend' and 'length' are fitted observation
    models. 'gene' adds an optional empirical gene effect. Missing template
    amounts use the reference RNA covariate. No synthesis rate is changed.
    """
    rows = list(rows)
    if method == "reference":
        model = dict(beta=0.0, gamma=0.0, x_center=0.0)
        return shares_with_model(rows, model)
    if method == "rna":
        weights = [float(r["total_templates"]) * float(r["aa"])
                   if r.get("total_templates") is not None else 0.0 for r in rows]
        if any(w < 0 or not math.isfinite(w) for w in weights):
            raise ValueError("Invalid template amount")
        total = sum(weights)
        return [w / total if total else 0.0 for w in weights]
    if method not in ("blend", "length", "gene"):
        raise ValueError("Unknown footprint observation model")
    models, effects = _prior()
    return shares_with_model(rows, models["length" if method == "gene" else method],
                             effects if method == "gene" else None)


def expected_counts(rows, assigned_cds_reads, method="length"):
    """Expected counts among reads assigned to exactly the supplied support."""
    if not math.isfinite(assigned_cds_reads) or assigned_cds_reads < 0:
        raise ValueError("Invalid assigned library depth")
    return [assigned_cds_reads * s for s in footprint_shares(rows, method)]


def occupancy_bounds(row, active_fraction=0.5, min_aa_s=MIN_AA_S,
                     max_aa_s=MAX_AA_S, spacing_aa=SPACING_AA):
    """Physical occupancy bounds for one fixed flux, independent of RPF shares.

    Bounds are conditional on the speed, spacing and active-template assumptions.
    Missing template amounts leave the packing limit unknown.
    """
    n0, _, _ = log_features(row, 0)
    if not (0 <= active_fraction <= 1 and 0 < min_aa_s <= max_aa_s and spacing_aa > 0):
        raise ValueError("Invalid physical assumptions")
    m = row.get("active_templates")
    if m is None and row.get("total_templates") is not None:
        m = float(row["total_templates"]) * active_fraction
    if m is not None and (not math.isfinite(float(m)) or float(m) < 0):
        raise ValueError("Invalid active templates")
    if (m is not None and row.get("total_templates") is not None
            and float(m) > float(row["total_templates"])):
        raise ValueError("Active templates exceed total templates")
    demand = n0 * REFERENCE_AA_S
    lower = demand / max_aa_s
    upper_speed = demand / min_aa_s
    capacity = float(m) * float(row["aa"]) / spacing_aa if m is not None else None
    upper = min(upper_speed, capacity) if capacity is not None else upper_speed
    return dict(minimum_ribosomes=lower, maximum_ribosomes=upper,
                packing_capacity=capacity,
                feasible=(lower <= upper if capacity is not None or demand == 0 else None),
                maximum_chains_h=(3600 * max_aa_s * float(m) / spacing_aa
                                  if m is not None else None))


def feasibility(rows, shares, active_fraction=0.5, min_aa_s=MIN_AA_S,
                max_aa_s=MAX_AA_S, spacing_aa=SPACING_AA, total_ribosomes=None):
    """Conditional total-ribosome interval if shares were physical occupancies.

    The intersection enforces fixed gene fluxes, speed bounds and illustrative
    packing. The result can be empty. Missing template stocks leave packing
    constraints unknown. No flux or occupancy is silently changed.
    """
    rows, shares = list(rows), list(shares)
    if (len(rows) != len(shares) or not 0 <= active_fraction <= 1
            or not 0 < min_aa_s <= max_aa_s or spacing_aa <= 0):
        raise ValueError("Invalid feasibility inputs")
    if any(not math.isfinite(s) or s < 0 for s in shares):
        raise ValueError("Invalid shares")
    if shares and not math.isclose(sum(shares), 1, rel_tol=1e-7):
        raise ValueError("Shares must sum to one")
    lower, upper = 0.0, math.inf
    lower_gene, upper_gene, missing, details = None, None, [], []
    ref_total = 0.0
    for r, share in zip(rows, shares):
        n0, _, _ = log_features(r, 0)
        ref_total += n0
        demand = n0 * REFERENCE_AA_S
        if share == 0:
            lo, hi = (math.inf, 0.0) if demand > 0 else (0.0, math.inf)
        else:
            lo, hi = demand / (max_aa_s * share), demand / (min_aa_s * share)
            m = r.get("total_templates")
            if m is None:
                missing.append(r["gene"])
            else:
                hi = min(hi, float(m) * active_fraction * float(r["aa"]) / spacing_aa / share)
        if lo > lower:
            lower, lower_gene = lo, r["gene"]
        if hi < upper:
            upper, upper_gene = hi, r["gene"]
        details.append((r["gene"], lo, hi))
    reference = ref_total if total_ribosomes is None else float(total_ribosomes)
    if not math.isfinite(reference) or reference < 0:
        raise ValueError("Invalid reference ribosome count")
    return dict(feasible=lower <= upper, minimum_total=lower,
                maximum_total=None if math.isinf(upper) else upper,
                lower_binding_gene=lower_gene, upper_binding_gene=upper_gene,
                reference_total=reference,
                reference_violations=[g for g, lo, hi in details if not lo <= reference <= hi],
                missing_capacity_genes=missing)
