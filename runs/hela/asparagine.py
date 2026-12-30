"""Cytosolic Asp, Asn and their charged tRNAs. Amounts are fmol/cell, time h.

ASNS uses Asp + Gln + ATP -> Asn + Glu + AMP + PPi. NARS1 and
DARS1 each use one ATP -> AMP + PPi per aminoacylation. Translation
releases the amino acid from charged tRNA into protein. The tRNA carrier
is retained. Its G/Q modification is a separate property of the same
carrier, so the total pools are shared with queuine.py.

Human ASNS WT, 37 C, pH 8, Table 1, doi:10.1038/s41467-024-54912-9:
Km Asp 0.25 mM, Gln 0.9 mM, kcat 0.83/s with Asp varied and
0.49/s with Gln varied. Independent saturation is an approximation.
ATP half-saturation 1 mM is assumed. The lower apparent kcat is used
for the joint law. These are purified-enzyme values, not HeLa rates.

Human DARS1 aminoacylation, PMCID PMC2707213,
Table 2), pH 7.4, 37 C, transcript tRNA: kcat 0.22/s, Km tRNA
0.160 uM, Asp 0.016 mM, ATP 0.515 mM. Human NARS1 ATP/PPi
exchange, PMCID PMC3868750, Table 1, gives Asn 0.460 mM and ATP
0.970 mM. These activation constants are borrowed for charging, and
DARS1's tRNA half-saturation is borrowed for NARS1. The effective
charging turnovers below are calibrated to reference translational
demand and assumed 90% charging. They absorb access, assay context,
and missing kinetic steps, and need not equal purified turnover.

Initial Asp 8 mM is a HeLa cytoplasmic preparation estimate
(PMID 9443077). Asn 0.5 mM, ATP 1 mM, Gln 5 mM, 90% charging
and 1/h spontaneous deacylation are replaceable assumptions. External
supply/export are effective open boundaries fitted at the reference,
with any explicit GOT2 input subtracted before fitting. Protein
degradation returns residues immediately to the free pools. This
assumes complete recovery in the cytosol and no peptide delay.
"""
from dataclasses import dataclass
import math

import numpy as np

from .energetics import MOLECULES_PER_FMOL
from .expression import CODES
from .turnover import GROWTH_H_INV


GENES = (("ASNS", "P08243"), ("NARS1", "O43776"), ("DARS1", "P14868"))
STAGES = ("aspartate_fmol", "asparagine_fmol", "charged_trna_asp_fmol", "charged_trna_asn_fmol")


def saturation(value, half):
    value = max(0.0, float(value))
    return value / (half + value)


@dataclass(frozen=True)
class AsparagineFlux:
    dstate_h: np.ndarray
    atp_to_amp_fmol_h: float
    glutamine_fmol_h: float
    readouts: dict


class Asparagine:
    """One stock per free amino acid and one charged subset per tRNA pool."""

    stages = STAGES

    def __init__(self, program, cytosol_pl, *, trna_u, reference_u=None,
                 aspartate_reference_fmol_h=0.0, aspartate_mM=8.0,
                 asparagine_mM=0.5, reference_atp_mM=1.0,
                 reference_glutamine_mM=5.0, charged_fraction=0.9,
                 deacyl_h=1.0):
        positive = (cytosol_pl, aspartate_mM, asparagine_mM, reference_atp_mM,
                    reference_glutamine_mM, charged_fraction)
        if not all(math.isfinite(x) and x > 0 for x in positive) or charged_fraction >= 1:
            raise ValueError("Require positive concentrations and a charged fraction below one")
        if not all(math.isfinite(x) and x >= 0 for x in
                   (deacyl_h, aspartate_reference_fmol_h)):
            raise ValueError("Require nonnegative loss and reference input")
        if len(trna_u) != 4 or not all(math.isfinite(x) and x > 0 for x in trna_u):
            raise ValueError("Expected His, Asn, Asp, Tyr tRNA pools in uM equivalents")
        self.program = program
        # mM * pL = fmol. uM * pL / 1000 = fmol.
        self.volume = float(cytosol_pl)
        self.total = np.array([trna_u[2], trna_u[1]], dtype=float) * self.volume / 1000
        self.charged_fraction = float(charged_fraction)
        self.deacyl_h = float(deacyl_h)
        self.asp_asn_columns = np.array([
            [float(c in ("GAC", "GAU")), float(c in ("AAC", "AAU"))]
            for c in CODES
        ])
        self.residue_fractions = program.codons @ self.asp_asn_columns
        # Reference protein turnover and completed translation use the same
        # residue composition. Only intrinsic degradation releases residues.
        self.ref_demand = self._demand(program.budget_h)
        self.ref_recycle = self._demand(program.chains * program.intrinsic)
        self.ref_free = np.array([aspartate_mM, asparagine_mM]) * self.volume
        self.ref_charged = self.total * self.charged_fraction
        self.ref_atp = float(reference_atp_mM)
        self.ref_gln = float(reference_glutamine_mM)
        self.growth_ref = float(GROWTH_H_INV)
        if reference_u is None:
            reference_u = {
                g: program.chains[program.names.index(g)] / program.c.copies_per_u
                for g, _ in GENES
            }
        self.reference_u = {g: float(reference_u[g]) for g, _ in GENES}
        if not all(math.isfinite(x) and x > 0 for x in self.reference_u.values()):
            raise ValueError("Reference ASNS, NARS1 and DARS1 must be positive")
        self.ref_charge = self.ref_demand + (self.deacyl_h + self.growth_ref) * self.ref_charged
        # A separable rate law, calibrated at the reference. A chain has
        # one active site, including two sites per homodimer.
        factors = self._charge_factors(self.ref_free, self.ref_charged, self.ref_atp)
        enzyme = np.array([self.reference_u["DARS1"], self.reference_u["NARS1"]])
        enzyme *= self.volume / 1000
        self.effective_kcat_s = self.ref_charge / (3600 * enzyme * factors)
        asns_ref = self._asns(self.ref_free[0], self.ref_atp, self.ref_gln,
                              self.reference_u["ASNS"])
        deacyl_ref = self.deacyl_h * self.ref_charged
        # Signed residual at reference. Positive values represent uptake
        # from an unresolved buffered source, negative values export.
        required = (self.ref_charge - self.ref_recycle - deacyl_ref
                    + self.growth_ref * self.ref_free)
        required += np.array([asns_ref - aspartate_reference_fmol_h, -asns_ref])
        self.boundary_in = np.maximum(required, 0)
        self.boundary_out = np.maximum(-required, 0)

    def _demand(self, complete_h):
        residues = np.asarray(complete_h) * self.program.length
        return residues @ self.residue_fractions / MOLECULES_PER_FMOL

    def _charge_factors(self, free, charged, atp):
        uncharged_u = np.maximum(0, self.total - charged) * 1000 / self.volume
        free_mM = np.maximum(0, free) / self.volume
        aa_half = np.array([0.016, 0.460])
        atp_half = np.array([0.515, 0.970])
        return (free_mM / (aa_half + free_mM)
                * np.maximum(0, atp) / (atp_half + max(0, atp))
                * uncharged_u / (0.160 + uncharged_u))

    def _asns(self, asp, atp, gln, enzyme_u):
        return (3600 * 0.49 * max(0, enzyme_u) * self.volume / 1000
                * saturation(asp / self.volume, 0.25)
                * saturation(gln, 0.9) * saturation(atp, 1.0))

    def initial(self):
        return np.concatenate((self.ref_free, self.ref_charged)).copy()

    def availability(self, state):
        charged = np.maximum(0, np.asarray(state)[2:4])
        # Reference-normalized, conservative common elongation multiplier.
        # The smaller of the two charged fractions limits the shared rate.
        return float(min(1.0, np.min(charged / self.ref_charged)))

    def flux(self, state, *, active_u, atp_mM, glutamine_mM,
             aspartate_fmol_h, expr, growth_h):
        free = np.maximum(0, np.asarray(state)[:2])
        charged = np.maximum(0, np.asarray(state)[2:4])
        asns = self._asns(free[0], atp_mM, glutamine_mM, active_u["ASNS"])
        enzyme = np.maximum(0, [active_u["DARS1"], active_u["NARS1"]]) * self.volume / 1000
        charge = (3600 * self.effective_kcat_s * enzyme
                  * self._charge_factors(free, charged, atp_mM))
        demand = self._demand(expr.complete_h)
        recycle = self._demand(expr.retired_h)
        deacyl = self.deacyl_h * charged
        boundary_out = self.boundary_out * free / self.ref_free
        boundary = self.boundary_in - boundary_out
        # The upstream GOT2 flux is an input of Asp. No fixed replacement
        # for a changed GOT2 rate is introduced.
        source = np.array([max(0, aspartate_fmol_h) - asns, asns])
        dfree = (source - charge + recycle + deacyl + boundary
                 - growth_h * free)
        dcharged = charge - demand - deacyl - growth_h * charged
        # The common translation budget already debits one ATP -> AMP
        # per incorporated residue. Replace those implicit Asp/Asn costs
        # with the actual charging flux, including deacylation cycles.
        amp_adjust = float(np.sum(charge - demand) + asns)
        balance = (dfree + dcharged
                   - (source + recycle + boundary - demand - growth_h * (free + charged)))
        return AsparagineFlux(
            np.concatenate((dfree, dcharged)), amp_adjust, float(asns),
            {
                "asns_fmol_h": float(asns),
                "asp_charge_fmol_h": float(charge[0]),
                "asn_charge_fmol_h": float(charge[1]),
                "asp_demand_fmol_h": float(demand[0]),
                "asn_demand_fmol_h": float(demand[1]),
                "asp_recycle_fmol_h": float(recycle[0]),
                "asn_recycle_fmol_h": float(recycle[1]),
                "asp_boundary_in_fmol_h": float(self.boundary_in[0]),
                "asn_boundary_in_fmol_h": float(self.boundary_in[1]),
                "asp_boundary_out_fmol_h": float(boundary_out[0]),
                "asn_boundary_out_fmol_h": float(boundary_out[1]),
                "asp_balance_fmol_h": float(balance[0]),
                "asn_balance_fmol_h": float(balance[1]),
                "asp_effective_kcat_s": float(self.effective_kcat_s[0]),
                "asn_effective_kcat_s": float(self.effective_kcat_s[1]),
                "asp_charged_fraction": float(charged[0] / self.total[0]),
                "asn_charged_fraction": float(charged[1] / self.total[1]),
            },
        )
