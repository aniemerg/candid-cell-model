"""Conditional transcript stocks for fixed translation flux.

The estimator is optional. It changes no protein flux, speed, ribosome pool or
energy budget. Source forecasts are family-held-out smFISH corrections. The
projection enforces a conditional packing limit on the *cohort* totals.
"""

import csv
from functools import lru_cache
import gzip
import math
from pathlib import Path

import numpy as np

FROZEN = Path(__file__).resolve().parents[2] / "calibration/hela/frozen/template_estimate"
METHODS = ("nagaraj", "midpoint", "n_fit", "n_encode_fit", "n_encode_length_fit")


@lru_cache(maxsize=1)
def features():
    with gzip.open(FROZEN / "features.csv.gz", "rt", newline="") as stream:
        return tuple(dict(r) for r in csv.DictReader(stream))


def _prior(program, method, scope):
    if method not in METHODS or scope not in ("focused", "global"):
        raise ValueError("Unknown transcript method or scope")
    ref = np.asarray(program.templates, dtype=float)
    names = tuple(program.names)
    index = {g: i for i, g in enumerate(names)}
    explicit = set(program.genes)
    rows = features()
    scale = float(program.c.size_scale) * program.config.total_mrna / 580000.0
    if scope == "focused":
        lookup = {r["gene_symbol"]: float(r[method]) for r in rows}
        p = ref.copy()
        for g in explicit:
            if g in lookup:
                p[index[g]] = scale * lookup[g]
        rest = np.array([g not in explicit for g in names])
        remaining = ref.sum() - p[~rest].sum()
        if remaining <= 0 or ref[rest].sum() <= 0:
            raise ValueError("No remaining templates for bulk cohorts")
        p[rest] *= remaining / ref[rest].sum()
        return p, None
    groups = np.array(
        [
            index.get(
                r["gene_symbol"],
                index.get(r["bulk_group"], index.get("unassigned", len(names) - 1)),
            )
            if r["gene_symbol"] in explicit
            else index.get(r["bulk_group"], index.get("unassigned", len(names) - 1))
            for r in rows
        ],
        dtype=int,
    )
    weight = np.array([float(r[method]) for r in rows])
    p = np.bincount(groups, weights=weight, minlength=len(names))
    # Missing source support retains the corresponding program stock.
    p[p <= 0] = ref[p <= 0] / scale
    p *= ref.sum() / p.sum()
    return p, (groups, weight)


def _project(prior, lower, total):
    """Minimize generalized KL to prior subject to lower bounds and sum."""
    if np.any(prior <= 0) or np.any(lower < 0) or not np.all(np.isfinite(lower)):
        raise ValueError("Projection requires positive prior and finite lower bounds")
    if lower.sum() >= total:
        raise ValueError("Packing lower bounds exhaust the transcript budget")
    lo, hi = 0.0, total / prior.sum()
    for _ in range(80):
        mid = (lo + hi) / 2
        if np.maximum(lower, mid * prior).sum() > total:
            hi = mid
        else:
            lo = mid
    return np.maximum(lower, ((lo + hi) / 2) * prior)


def estimate_templates(
    program,
    *,
    method="n_encode_fit",
    scope="focused",
    speed_aa_s=None,
    active_fraction=None,
    max_packing=0.99,
    project=True,
):
    """Return cohort counts and provenance for a fixed synthesis program.

    speed_aa_s and active_fraction are scenarios. None uses the program's
    existing values. max_packing leaves an assumed margin below full packing.
    When project=False, report violations without changing the prior. An
    impossible budget raises ValueError when projection is requested.
    """
    speed = program.config.speed_aa_s if speed_aa_s is None else speed_aa_s
    active = (
        np.asarray(program.active, dtype=float)
        if active_fraction is None
        else np.full(len(program.names), active_fraction, dtype=float)
    )
    if not (
        math.isfinite(speed)
        and speed > 0
        and 0 < max_packing <= 1
        and np.all(np.isfinite(active))
        and np.all((active > 0) & (active <= 1))
    ):
        raise ValueError("Invalid speed, active fraction or packing margin")
    prior, _ = _prior(program, method, scope)
    total = float(np.sum(program.templates))
    occupied = np.asarray(program.budget_h) * program.length / (3600 * speed)
    lower = occupied * program.config.spacing_aa / (active * program.length * max_packing)
    counts = _project(prior, lower, total) if project else prior.copy()
    packing = np.divide(
        occupied * program.config.spacing_aa,
        counts * active * program.length,
        out=np.full_like(counts, math.inf),
        where=counts > 0,
    )
    meta = dict(
        method=method,
        scope=scope,
        projected=project,
        speed_aa_s=float(speed),
        max_packing=float(max_packing),
        total_templates=total,
        active_fractions=active.tolist(),
        required_ribosomes=float(occupied.sum()),
        available_ribosomes=float(program.particles),
        ribosome_budget_feasible=bool(occupied.sum() < program.particles),
        minimum_total_templates=float(lower.sum()),
        prior_violations=[g for g, v in zip(program.names, prior < lower, strict=True) if v],
        packing_violations=[
            g for g, v in zip(program.names, packing > max_packing + 1e-10, strict=True) if v
        ],
        max_active_packing=float(packing.max()),
        kl_displacement=float(np.sum(counts * np.log(counts / prior) - counts + prior)),
        source="family-held-out Battich spot calibration; see data/template_estimate/README.md",
    )
    return counts, meta


def lift_global(program, counts, method):
    """Disaggregate global cohort totals in prior gene proportions for scoring.

    This does not claim gene-resolved fluxes. Cohorts without source support
    cannot be assigned to individual genes.
    """
    _, support = _prior(program, method, "global")
    groups, weight = support
    denom = np.bincount(groups, weights=weight, minlength=len(program.names))
    values = np.asarray(counts)[groups] * weight / denom[groups]
    return {r["gene_symbol"]: float(v) for r, v in zip(features(), values, strict=True)}
