"""HeLa chain maintenance in hours, with intrinsic loss and growth separated.

Zecha et al. (2018), doi:10.1074/mcp.RA118.000583, pulse-SILAC/TMT
of growing HeLa. Source rates and limitations are beside the extracted data in
calibration/hela/data/turnover. The fixed 50% log shrinkage and percentile
limits are assumptions. Frozen parameters and per-accession rates are in
calibration/hela/frozen/turnover. Values refer to whole chains, including
assembled and inactive molecules. They do not specify active fractions.
"""
from functools import lru_cache
import json
from pathlib import Path

import numpy as np

FROZEN = Path(__file__).resolve().parents[2] / "calibration/hela/frozen/turnover"
DOUBLING_H = 24.67  # Boisvert et al., doi:10.1074/mcp.M111.011429, growing HeLa
GROWTH_H_INV = np.log(2) / DOUBLING_H
ATP_EQ_PER_RESIDUE = 4.0  # 2 ATP equivalents for aminoacylation, ~2 GTP per residue


def fit_prior(rows):
    """Fit only unique, unambiguous positive intrinsic rates in Zecha's subset."""
    from collections import Counter
    counts = Counter(r["uniprot_accession"] for r in rows)
    rates = np.array([float(r["intrinsic_degradation_h_inv"])
                      for r in rows if r["intrinsic_degradation_h_inv"]
                      and r["multiple_base_accessions"] == "false"
                      and counts[r["uniprot_accession"]] == 1])
    rates = rates[np.isfinite(rates) & (rates > 0)]
    log_rate = np.log(rates)
    low, high = np.quantile(log_rate, [.025, .975])
    return dict(typical=float(np.exp(np.median(log_rate))),
                lower=float(np.exp(low)), upper=float(np.exp(high)),
                weight=0.5, n=int(len(rates)),
                low_sensitivity=float(np.exp(np.quantile(log_rate, .10))),
                high_sensitivity=float(np.exp(np.quantile(log_rate, .90))))


def shrink_rate(raw, prior):
    """Geometric blend after winsorizing. Missing observations use the median."""
    if raw is None:
        return prior["typical"]
    bounded = np.clip(raw, prior["lower"], prior["upper"])
    w = prior["weight"]
    return float(np.exp(w * np.log(bounded) + (1 - w) * np.log(prior["typical"])))


def replacement(copies, intrinsic_h_inv, growth_h_inv=GROWTH_H_INV):
    """Chains/hour for a constant per-cell stock in exponentially growing culture.

    Return intrinsic biochemical loss, population dilution and synthesis.
    Omit growth from the synthesis term when maintaining a nondividing cell.
    Do not apply continuous dilution as well as explicit cell division.
    """
    copies = np.asarray(copies, dtype=float)
    intrinsic_h_inv = np.asarray(intrinsic_h_inv, dtype=float)
    if np.any(copies < 0) or np.any(intrinsic_h_inv < 0) or growth_h_inv < 0:
        raise ValueError("Amounts and rates must be nonnegative")
    degradation = copies * intrinsic_h_inv
    dilution = copies * growth_h_inv
    return degradation, dilution, degradation + dilution


def translation(copies, intrinsic_h_inv, aa, growth_h_inv=GROWTH_H_INV):
    """High-energy phosphate equivalents/s for steady chain replacement."""
    _, _, synthesis = replacement(copies, intrinsic_h_inv, growth_h_inv)
    return synthesis * np.asarray(aa, dtype=float) * ATP_EQ_PER_RESIDUE / 3600


@lru_cache(maxsize=1)
def _rates():
    import csv
    import gzip
    with gzip.open(FROZEN / "rates.csv.gz", "rt", newline="") as f:
        return {r["accession"]: float(r["shrunk_h_inv"]) for r in csv.DictReader(f)}


def rate_for(accession):
    """Intrinsic loss per hour for a UniProt accession, with median fallback."""
    prior = json.loads((FROZEN / "settings.json").read_text())["prior"]
    return _rates().get(accession, prior["typical"])
