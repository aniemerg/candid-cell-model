"""Shared Pol II, P-TEFb and major-spliceosome capacity.

One Pol II contains one of each POLR2A–L subunit. Human assembly
structure and intermediates are described by doi:10.1038/s41467-026-76334-5
and runs/contributions/l04_polr2*. Nuclear delivery and other assembly
partners remain implicit. One CDK9–CCNT1 pair supports pause release.
The active pool is a stoichiometric upper bound, subject to the caller's
competence/delivery estimates.

For major splicing, one SF3a trimer, SF3b complex and U2-specific
SNRPA1/SNRPB2 accompany one Sm ring. See PMID 27720643, PMID 10882114,
and native l04_sf3b1/l04_sf3a. A quarter of the shared Sm stock is
allocated to U2; U1/U4/U5 are buffered. U2 RNA itself is buffered. SF1
and U2AF1/2 give a conservative 1:1 recognition capacity. Recognition
is rapid and reversible, and releases the factors on U2 engagement.
The U2 particle remains engaged until processing finishes. Native
l04_u2af and PMID 23273425 motivate the order. No extra RNA or protein
is created by these assignments.

All amounts are copies/cell. Free enzyme and bound substrate are
calculated by a one-site equilibrium. The common binding Kd is assumed
to be half the reference enzyme count. This is a fast-binding
approximation, not a measured HeLa binding constant.
"""
from dataclasses import dataclass
import math

import numpy as np


POL = (("POLR2A", "P24928"), ("POLR2B", "P30876"), ("POLR2C", "P19387"),
       ("POLR2D", "O15514"), ("POLR2E", "P19388"), ("POLR2F", "P61218"),
       ("POLR2G", "P62487"), ("POLR2H", "P52434"), ("POLR2I", "P36954"),
       ("POLR2J", "P52435"), ("POLR2K", "P53803"), ("POLR2L", "P62875"))
PTEFB = (("CDK9", "P50750"), ("CCNT1", "O60563"))
U2 = (("SF3A1", "Q15459"), ("SF3A2", "Q15428"), ("SF3A3", "Q12874"),
      ("SF3B1", "O75533"), ("SF3B2", "Q13435"), ("SF3B3", "Q15393"),
      ("SF3B4", "Q15427"), ("SF3B5", "Q9BWJ5"), ("SF3B6", "Q9Y3B4"),
      ("PHF5A", "Q7RTV0"), ("SNRPA1", "P09661"), ("SNRPB2", "P08579"))
SM = (("SNRPB", "P14678"), ("SNRPD1", "P62314"), ("SNRPD2", "P62316"),
      ("SNRPD3", "P62318"), ("SNRPE", "P62304"), ("SNRPF", "P62306"),
      ("SNRPG", "P62308"))
RECOGNITION = (("SF1", "Q15637"), ("U2AF1", "Q01081"), ("U2AF2", "P26368"))
GENES = (*POL, *PTEFB, *U2, *SM, *RECOGNITION)


@dataclass(frozen=True)
class Occupancy:
    pol_total: float
    pol_engaged: float
    pol_free: float
    pol_served: float
    u2_total: float
    u2_engaged: float
    u2_free: float
    u2_served: float
    recognition_free: float
    recognition_bound: float
    ptefb_bound_fraction: float
    transcription_drive: float
    recognition_drive: float
    u2_drive: float
    pause_drive: float


def free_binding(total, substrates, kd):
    """Free enzyme for equal-Kd binding to a collection of RNA sites."""
    total = max(0.0, float(total))
    substrates = max(0.0, float(substrates))
    b = kd + substrates - total
    root = math.sqrt(b * b + 4.0 * total * kd)
    free = 2.0 * total * kd / (root + b) if b >= 0 else (root - b) / 2.0
    return free, free / (kd + free)


class Machinery:
    """Stoichiometric capacities and reference-normalized rate controls."""

    def __init__(self, reference_copies, *, sm_u2_fraction=0.25, headroom=0.8):
        if not 0 < sm_u2_fraction <= 1 or not 0 < headroom < 1:
            raise ValueError("Require positive Sm allocation and fractional headroom")
        self.sm_fraction = sm_u2_fraction
        self.headroom = headroom
        self.reference_copies = reference_copies
        self.ref_totals = self.totals(reference_copies)
        if min(self.ref_totals) <= 0:
            raise ValueError("Positive reference nuclear machinery required")
        self.ref_pol_free = self.ref_totals[0]
        self.ref_u2_free = self.ref_totals[2]
        self.ref_rec_fraction = 0.5
        self.ref_pause_fraction = 0.5

    def totals(self, copies):
        def minimum(group):
            return min(max(0.0, float(copies[g])) for g, _ in group)
        return (minimum(POL), minimum(PTEFB),
                min(minimum(U2), self.sm_fraction * minimum(SM)), minimum(RECOGNITION))

    def calibrate(self, *, engaged, processed, precursor, paused):
        """Set the reference free capacities after initializing transit."""
        pol, ptefb, u2, rec = self.ref_totals
        self.ref_pol_free = pol - float(engaged)
        self.ref_u2_free = u2 - float(processed)
        if min(self.ref_pol_free, self.ref_u2_free) <= 0:
            raise ValueError("Reference nuclear transit exceeds available machinery")
        self.ref_rec_fraction = free_binding(rec, precursor, 0.5 * rec)[1]
        self.ref_pause_fraction = free_binding(ptefb, paused, 0.5 * ptefb)[1]

    def occupancy(self, *, engaged, processed, precursor, paused, active_copies):
        pol, ptefb, u2, rec = self.totals(active_copies)
        pol_free = max(0.0, pol - engaged)
        u2_free = max(0.0, u2 - processed)
        rec_free, rec_fraction = free_binding(rec, precursor, max(1.0, self.ref_totals[3] * .5))
        _, pause_fraction = free_binding(ptefb, paused, max(1.0, self.ref_totals[1] * .5))
        return Occupancy(
            pol, engaged, pol_free, min(1.0, pol / engaged) if engaged else 1.0,
            u2, processed, u2_free, min(1.0, u2 / processed) if processed else 1.0,
            rec_free, rec - rec_free,
            pause_fraction,
            pol_free / self.ref_pol_free,
            rec_fraction / self.ref_rec_fraction,
            u2_free / self.ref_u2_free,
            pause_fraction / self.ref_pause_fraction,
        )
