"""Allocate ribosome time for already-owned protein synthesis fluxes.

The reference uses a common elongation speed. Optional HeLa priors change
residence time, with the same total ribosome demand and unchanged gene fluxes.
Effective speeds absorb assay and model differences and are not measurements
of elongation. See calibration/hela/allocation.py for calibration context.
"""
from functools import lru_cache
import csv
import gzip
import json
import math
from pathlib import Path

import numpy as np

FROZEN = Path(__file__).resolve().parents[2] / "calibration/hela/frozen/allocation"
REFERENCE_AA_S = 6.0
MIN_AA_S = 3.0
MAX_AA_S = 12.0
SPACING_AA = 10.0


@lru_cache(maxsize=1)
def _prior():
    settings = json.loads((FROZEN / "settings.json").read_text())
    with gzip.open(FROZEN / "forecasts.csv.gz", "rt", newline="") as f:
        factors = {r["gene"]: float(r["correction_factor"]) for r in csv.DictReader(f)}
    return settings["beta"], factors, settings["default_method"]


def _project(log_weights, lower, upper, total):
    """Scale positive weights and clip to bounds while conserving their sum."""
    if np.any(upper < lower) or lower.sum() > total + 1e-8 or upper.sum() < total - 1e-8:
        raise ValueError("Requested flux and capacity bounds are incompatible")
    lo, hi = -100.0, 100.0
    for _ in range(90):
        middle = (lo + hi) / 2
        values = np.clip(np.exp(np.clip(log_weights + middle, -700, 700)), lower, upper)
        if values.sum() < total:
            lo = middle
        else:
            hi = middle
    values = np.clip(np.exp(np.clip(log_weights + (lo + hi) / 2, -700, 700)), lower, upper)
    if not math.isclose(float(values.sum()), float(total), rel_tol=1e-8, abs_tol=1e-8):
        raise ValueError("Could not conserve total ribosome demand within bounds")
    return values


def allocate_with_prior(rows, beta=0.0, factors=None, reference_aa_s=REFERENCE_AA_S,
                        min_aa_s=MIN_AA_S, max_aa_s=MAX_AA_S,
                        spacing_aa=SPACING_AA, enforce_capacity=False):
    """Allocate existing fluxes in chains/h across a specified set of genes.

    Rows contain gene, synthesis_chains_h, aa, and optional total_templates and
    active_templates. Missing RNA uses the reference weight. With capacity
    enforcement, incompatible fluxes raise ValueError. Without it, capacity
    violations are reported. Zero fluxes have zero occupancy.
    """
    if not (0 < min_aa_s <= reference_aa_s <= max_aa_s and spacing_aa > 0
            and 0 <= beta <= 1):
        raise ValueError("Invalid speed, spacing or blend")
    rows = list(rows)
    if len({r["gene"] for r in rows}) != len(rows):
        raise ValueError("Gene names must be unique")
    for r in rows:
        for k in ("synthesis_chains_h", "aa", "total_templates", "active_templates"):
            v = r.get(k)
            if v is not None and (not math.isfinite(float(v)) or float(v) < 0):
                raise ValueError("Invalid " + k)
        if float(r["aa"]) <= 0:
            raise ValueError("Protein length must be positive")
        if (r.get("total_templates") is not None and r.get("active_templates") is not None
                and float(r["active_templates"]) > float(r["total_templates"])):
            raise ValueError("Active templates exceed total templates")
    if not rows:
        return dict(reference_ribosomes=0.0, allocated_ribosomes=0.0, genes=[])
    flux = np.array([float(r["synthesis_chains_h"]) for r in rows]) / 3600
    aa = np.array([float(r["aa"]) for r in rows])
    base = flux * aa / reference_aa_s
    total = float(base.sum())
    positive = base > 0
    n = np.zeros(len(rows))
    if total:
        indices = np.flatnonzero(positive)
        log_ratio = np.array([
            math.log(float(rows[i]["total_templates"]) / float(rows[i]["synthesis_chains_h"]))
            if rows[i].get("total_templates") is not None and float(rows[i]["total_templates"]) > 0
            else np.nan for i in indices])
        valid = np.isfinite(log_ratio)
        center = float(np.median(log_ratio[valid])) if valid.any() else 0.0
        log_ratio = np.where(valid, log_ratio - center, 0.0)
        factors = factors or {}
        corrections = np.array([float(factors.get(rows[i]["gene"], 1.0)) for i in indices])
        if np.any(~np.isfinite(corrections)) or np.any(corrections <= 0):
            raise ValueError("Correction factors must be positive and finite")
        log_w = np.log(base[indices]) + beta * log_ratio + np.log(corrections)
        lower = flux[indices] * aa[indices] / max_aa_s
        upper = flux[indices] * aa[indices] / min_aa_s
        if enforce_capacity:
            for j, i in enumerate(indices):
                active = rows[i].get("active_templates")
                if active is None:
                    raise ValueError("Capacity requires active templates for " + rows[i]["gene"])
                upper[j] = min(upper[j], float(active) * aa[i] / spacing_aa)
        n[indices] = _project(log_w, lower, upper, total)
    result = []
    for i, r in enumerate(rows):
        active = r.get("active_templates")
        capacity = float(active) * aa[i] / spacing_aa if active is not None else None
        result.append(dict(gene=r["gene"], synthesis_chains_h=float(r["synthesis_chains_h"]),
                           aa=float(aa[i]), ribosomes=float(n[i]),
                           effective_elongation_aa_s=float(flux[i] * aa[i] / n[i]) if n[i] else None,
                           packed_capacity=float(capacity) if capacity is not None else None,
                           packing_fraction=float(n[i] / capacity) if capacity else None,
                           capacity_exceeded=(bool(n[i] > capacity + 1e-8) if capacity is not None else None)))
    return dict(reference_ribosomes=total, allocated_ribosomes=float(n.sum()), genes=result)


def allocate(rows, method=None, **kwargs):
    """Allocate fixed synthesis fluxes using the frozen HeLa prior.

    Uniform uses 6 aa/s. Hybrid adds the fitted RNA/flux blend. Shrunk also
    uses bounded, partly pooled Arango footprint corrections where available.
    """
    if method is None:
        method = _prior()[2]
    if method not in ("uniform", "hybrid", "shrunk"):
        raise ValueError("Unknown allocation method")
    if method == "uniform":
        return allocate_with_prior(rows, **kwargs)
    beta, factors, _ = _prior()
    return allocate_with_prior(rows, beta=beta, factors=factors if method == "shrunk" else None, **kwargs)
