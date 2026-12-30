"""Map tRNA modification to a normalized dwell proxy, not absolute speed.

Tuorto et al. doi:10.15252/embj.201899777, GSE102315. SF is the depleted
45-day condition, SFq the matched 20 nM supplement. SFqR is a separate
15-day rescue after 30 days of SF. Replenishing dose, constant conditions,
and transfer of short-pulse kinetics are assumptions. Only tRNA fractions
are used for the long-run comparison, never the extrapolated free base.
"""
from dataclasses import replace
import math
from itertools import product

import numpy as np

from .profile import load_profile
from .queuine import SPECIES, solve_pulse
from .salvage import TRNA_LOSS

PAIRS = {"His": ("CAC", "CAU"), "Asn": ("AAC", "AAU"),
         "Asp": ("GAC", "GAU"), "Tyr": ("UAC", "UAU")}
TARGETS = {codon: name for name, pair in PAIRS.items() for codon in pair}
REST = sorted("".join(c) for c in product("UACG", repeat=3)
              if "".join(c) not in (*TARGETS, "UAG", "UAA", "UGA"))
# SC03 l06_queuine.Decoding. Synthetic sensitivities of 0.8 vs 0.5
# per (U T) are only a relative speed ratio in this comparison.
RATE_RATIO = .8 / .5


def modified(days, *, dose_nm=20., carrier=1., extra_loss=TRNA_LOSS, export=0.,
             capacity=1., profile=None):
    p = (profile or load_profile()).pulse
    pulse = replace(p, uptake_u_h=p.uptake_u_h*capacity, export=export,
                    trna_loss=extra_loss)
    solution = solve_pulse(pulse, dose_nm, (0.,)*4, [24.*days],
                           carrier=carrier, rtol=2e-9)
    fractions = solution.y[1:5, -1] / p.pools
    return dict(zip(SPECIES, map(float, fractions), strict=True))


def rate_ratio(codon, law):
    """Q vs G transit speed at full substitution and equal charged supply."""
    if codon not in TARGETS or law == "null":
        return 1.
    if law == "his_asn":
        # The two consumers represented by the historical reporter only.
        return RATE_RATIO if TARGETS[codon] in ("His", "Asn") else 1.
    if law == "common":
        return RATE_RATIO
    if law == "yeast_direction":
        # Müller et al. NAR 2019, doi:10.1093/nar/gkz063, S. pombe.
        # Transfer direction only. Magnitude borrowed from SC03, sensitive
        # to species, methylation context and the footprint method.
        if codon in ("CAC", "GAC"):
            return RATE_RATIO
        if codon in ("AAU", "UAU"):
            return 1./RATE_RATIO
        return 1.
    raise ValueError(law)


def dwell(fraction, speed_ratio=RATE_RATIO, share=1.):
    """Dwell relative to all G. share of baseline time is Q-sensitive.

    The remaining time includes invariant reaction steps and traffic.
    SC03 uses parallel recognition fluxes. A mixture with fraction f
    increases the sensitive rate by (1−f) + f × speed_ratio.
    """
    if not 0. <= fraction <= 1. or not 0. <= share <= 1. or not speed_ratio > 0.:
        raise ValueError("Invalid fraction, share or relative speed")
    return 1. - share + share/(1. + fraction*(speed_ratio-1.))


def contrast(codon, depleted, supplemented, law="common", share=1.):
    """Predicted log2 SF/supplemented occupancy, for fixed sampling and flux."""
    if codon not in TARGETS:
        if codon not in REST:
            raise ValueError(codon)
        return 0.
    gene = TARGETS[codon]
    ratio = rate_ratio(codon, law)
    return math.log2(dwell(depleted[gene], ratio, share) /
                     dwell(supplemented[gene], ratio, share))
