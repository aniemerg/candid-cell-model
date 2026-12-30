"""Absolute protein inputs for the reduced HeLa cell, in chains per cell.

Raw columns of Dolgalev et al., doi:10.3390/ijms24032081 Table S3,
mapped using accession. The authors give 200–300 pg protein per cell
(§2 and methods). We use 250 pg as a size prior and allocate 90% to
the proteins with mapped IDs, a rounding of the assigned share of
copies in Table S1 (88.8–94.64% in the first five studies). Identified
copy fraction is a proxy for mass fraction. Also evaluate sensitivity.
A protein input is whole-cell, including free, assembled and inaccessible
forms. Translation, assembly, location and activity belong to the caller.
"""
from dataclasses import dataclass

import numpy as np

DA_PER_PG = 6.02214076e11  # 1 Da × 10^12 pg/g divided by Avogadro's number
PROTEIN_PG = 250.0
IDENTIFIED_FRACTION = 0.90
METHODS = ("typical", "raw_median", "mass_median", "mass_geomean", "paired_geomean")


@dataclass(frozen=True)
class Abundance:
    """Copies per cell for each accession, with a between-study range."""

    detections: np.ndarray
    methods: dict[str, np.ndarray]
    low: np.ndarray
    high: np.ndarray
    study_pg: np.ndarray


def pg(copies, mass_da):
    return np.nansum(np.asarray(copies) * np.asarray(mass_da), axis=-1) / DA_PER_PG


def estimate(copies, mass_da, identified_pg=PROTEIN_PG * IDENTIFIED_FRACTION):
    """Fit only the study columns supplied. Rows absent in all are unestimated.

    A copy-median comparator keeps each study on its reported scale. For
    the mass models, scale columns to the same assigned mass before taking
    a median or geometric mean. The paired comparator learns relative column
    shifts from median log ratios on overlaps only. Jointly rescale consensus
    estimates to the assigned mass, including single detections in the budget.
    """
    x, mass = np.asarray(copies, dtype=float), np.asarray(mass_da, dtype=float)
    if x.ndim != 2 or x.shape[0] != len(mass) or np.any(mass <= 0) or identified_pg <= 0:
        raise ValueError("Expected proteins × studies and positive masses")
    if np.any(x <= 0) or np.any(np.isinf(x)):
        raise ValueError("Use NaN for missing abundance. Resolve any detected zeros explicitly.")
    n = np.sum(np.isfinite(x), axis=1)
    covered = n > 0
    found = x[covered]
    study_pg = pg(found.T, mass[covered])
    if np.any(study_pg <= 0):
        raise ValueError("No assigned mass in a training study")
    norm = found * (identified_pg / study_pg)
    log_copy = np.log2(found)
    # Every pair gets its own intercept. No study needs a complete proteome.
    delta = np.array([np.nanmedian(log_copy - v[:, None], axis=0) for v in log_copy.T])
    if not np.isfinite(delta).all():
        raise ValueError("Disjoint studies need a separate scale reference")
    paired = log_copy - delta.mean(axis=0)
    raw_median = np.nanmedian(found, axis=1)
    typical = np.full(len(found), np.median(raw_median))
    preliminary = dict(typical=typical, raw_median=raw_median,
                       mass_median=np.nanmedian(norm, axis=1),
                       mass_geomean=2 ** np.nanmean(np.log2(norm), axis=1),
                       paired_geomean=2 ** np.nanmean(paired, axis=1))

    def expand(vector):
        out = np.full(len(n), np.nan)
        out[covered] = vector
        return out

    methods = {}
    for name, values in preliminary.items():
        if name not in ("typical", "raw_median"):
            values = values * identified_pg / pg(values, mass[covered])
        methods[name] = expand(values)
    # Range after one common mass adjustment per study, independent of model.
    low = expand(np.nanmin(norm, axis=1))
    high = expand(np.nanmax(norm, axis=1))
    return Abundance(n, methods, low, high, study_pg)
