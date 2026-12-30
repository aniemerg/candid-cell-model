"""Shared cytosolic glucose-phosphate and uridine chemistry.

Amounts are fmol/cell, time h, concentrations mM. The galactose program
owns cytosolic UDP-glucose, UDP and UMP in HeLa U (µM equivalents).
This module owns G1P and UTP only. The metabolic program owns G6P and
glycogen. The caller routes the PGM1 flux to G6P and uses the actual
store/release rates once in each relevant pool.

Human PGM1 WT, PMID 25288802, reports kcat 143/s and apparent G1P
Km 80 µM. The native l10_pgm1 approximation uses G6P:G1P equilibrium
10:1. A symmetric convenience denominator preserves that ratio.
The enzyme amount assumes competent, Mg-bound, primed chains.
Human UGP2, PMID 31820119, gives apparent G1P and MgUTP Km
0.404 and 0.917 mM in vitro. The 100/s turnover is an assumed
effective capacity, not a HeLa measurement. One uridylation releases
one PPi. The combined cell uses delivered UGP2 octamers and reversible
uridylation against the same PPi that feeds PPA1. Gal1P competition
is omitted.

Human CMPK1, doi:10.1046/j.1432-1033.2003.03537.x, Table 1, is a
reversible ATP-dependent UMP kinase. Use an assumed 10/s effective
turnover and 0.10 mM UMP half-point, with unit equilibrium and
20/50 µM ATP/free ADP half-points borrowed from guanylate.py.
CMP competition is buffered. NT5C3A hydrolyzes UMP to uridine and
Pi. Native l05_ump_outside borrows 0.32 mM UMP Km from human red
cells (PMID 6311532); 6/h is an assumed turnover, with 0.08 mM
buffered CMP competing at its 0.16 mM midpoint.

UTP 0.567 mM is the mammalian whole-cell mean of Traut, PMID
7877593, borrowed as accessible cytosol. G1P starts at PGM equilibrium
if a G6P amount is supplied. Unresolved UMP supply is an explicit
external boundary, and recovered RNA U returns to UMP with an assumed
90% yield. Other pyrimidine synthesis and utilization remain outside
this link. NME1/2 are shared with guanylate.py. Their UDP charging
rate must be passed in from its joint GDP/UDP calculation.
"""
from dataclasses import dataclass
import math
from typing import ClassVar

import numpy as np

from .guanylate import reversible_transfer


GENES = (("PGM1", "P36871"), ("UGP2", "Q16851"),
         ("CMPK1", "P30085"), ("NT5C3A", "Q9H0P0"))
PPA = (("PPA1", "Q15181"),)


def hydrolysis(ppi_mM, active_u, cytosol_pl):
    """Return fmol PPi hydrolyzed per cell per h by Mg-loaded PPA1.

    Human recombinant cytosolic PPA1, 25 °C single-injection ITC at
    3 mM MgCl2, apparent Km 53 µM and kcat 249/s (Fig 5c, PMC13826426).
    Borrow these active-site constants for the two sites per dimer
    in l06_ppa1_dimer. Use the bl_cof_ppa1 effective Mg occupancy in
    place of fixed assay Mg. Substrate speciation and Pi inhibition
    are unresolved. Each turnover sends 2 Pi to buffered phosphate.
    """
    sites = max(0., active_u["PPA1"]) * cytosol_pl / 1000.
    return sites * 249. * 3600. * saturation(max(0., ppi_mM), .053)


STAGES = ("glucose_1p_fmol", "utp_fmol")
INDEX = {name: i for i, name in enumerate(STAGES)}


def saturation(value, half):
    value = max(0.0, value)
    return value / (half + value)


@dataclass(frozen=True)
class UridineFlux:
    dstate_h: np.ndarray
    pgm_to_g6p_fmol_h: float  # signed G1P -> G6P
    udp_glc_change_u_h: float  # add to existing cytosolic pool
    udp_change_u_h: float
    ump_change_u_h: float
    atp_to_adp_fmol_h: float  # CMPK1 plus the supplied UDP -> UTP rate
    readouts: dict
    cmp_charge_fmol_h: float = 0.0
    cmp_hydrolysis_fmol_h: float = 0.0
    ump_hydrolysis_fmol_h: float = 0.0


@dataclass(frozen=True)
class Uridine:
    stages: ClassVar[tuple[str, ...]] = STAGES
    chemistry: bool = True
    initial_utp_mM: float = 0.567
    # GYS donor Km is a scenario assumption. Native l10_gys1 uses a
    # dilute donor law; 0.1 mM provides a saturating continuation.
    gys_udp_glc_half_mM: float = 0.1
    reference_udp_glc_mM: float = 0.09
    # Native l10_pygl: 0.5 mM UDP-glucose leaves 77% activity
    # at 1 mM Pi for recombinant hepatic PYGL. Competitive proxy.
    pygl_udp_glc_inhibition_mM: float = 1.67
    pgm_kcat_s: float = 143.0
    ugp_kcat_s: float = 100.0
    cmpk_kcat_s: float = 10.0
    nt5c3a_kcat_h: float = 6.0
    ump_supply_fmol_h: float = 0.035
    rna_recovery: float = 0.9
    utp_rna_half_mM: float = 0.080

    def __post_init__(self):
        vals = (self.initial_utp_mM, self.pgm_kcat_s, self.ugp_kcat_s,
                self.cmpk_kcat_s, self.nt5c3a_kcat_h, self.ump_supply_fmol_h)
        positive = (self.gys_udp_glc_half_mM, self.reference_udp_glc_mM,
                    self.pygl_udp_glc_inhibition_mM, self.utp_rna_half_mM)
        if (not all(math.isfinite(x) and x >= 0 for x in vals)
                or not all(math.isfinite(x) and x > 0 for x in positive)
                or not 0 <= self.rna_recovery <= 1):
            raise ValueError("Invalid uridine parameters")

    def initial(self, cytosol_pl, *, g6p_fmol=None):
        if not math.isfinite(cytosol_pl) or cytosol_pl <= 0:
            raise ValueError("Positive cytosol volume required")
        # G6P is a shared G6P/F6P equivalent; its accessible fraction is
        # unresolved. Initialize G1P at the assumed 10:1 PGM equilibrium.
        g1p = (0.04 * cytosol_pl if g6p_fmol is None else 0.1 * max(0.0, g6p_fmol))
        return np.array((g1p, self.initial_utp_mM * cytosol_pl))

    def factors(self, udp_glc_u, cytosol_pl):
        """Store and release multipliers for the existing metabolic rates."""
        if not self.chemistry:
            return 1.0, 1.0
        # U is µM in the reference cytosol. The conversion is independent
        # of volume, provided both pools use the same HeLa U.
        donor = max(0.0, udp_glc_u) / 1000.0
        k = self.gys_udp_glc_half_mM
        ref = self.reference_udp_glc_mM
        store = saturation(donor, k) / saturation(ref, k)
        ki = self.pygl_udp_glc_inhibition_mM
        release = (1.0 + ref / ki) / (1.0 + donor / ki)
        return store, release

    def availability(self, state, cytosol_pl):
        """UTP factor for RNA synthesis, using the shared transcription proxy."""
        if not self.chemistry:
            return 1.0
        utp = max(0.0, state[INDEX["utp_fmol"]]) / cytosol_pl
        ref = saturation(self.initial_utp_mM, self.utp_rna_half_mM)
        return min(1.0, saturation(utp, self.utp_rna_half_mM) / ref) if ref else 0.0

    def flux(self, state, *, active_u, g6p_fmol, udp_glc_u, udp_u, ump_u,
             atp_mM, adp_mM, growth_h, cytosol_pl, store_fmol_h,
             release_fmol_h, udp_charge_fmol_h=0.0, rna_u_fmol_h=0.0,
             decay_u_fmol_h=0.0, cmp_mM=None, cdp_mM=None,
             ump_supply_fmol_h=None, ppi_mM=None):
        """Return changes to the two states and shared-pool corrections.

        Rates for storage and release are the *realized*, factor-adjusted
        metabolic rates. UDP charging is the signed rate from guanylate's
        shared NME calculation. RNA rates are the actual U incorporation
        and decay rates after any availability controls.
        """
        g1p, utp = (max(0.0, x) for x in state)
        vol = cytosol_pl
        if not self.chemistry:
            return UridineFlux(np.zeros(2), 0.0, 0.0, 0.0, 0.0, 0.0, {})
        pgm, ugp, cmpk, nt = (max(0.0, active_u[g]) * vol / 1000.0 for g, _ in GENES)
        one, six, triphos = g1p / vol, max(0.0, g6p_fmol) / vol, utp / vol
        # PGM1 is reversible. Equal binding scales with reverse 0.1
        # preserves the 10:1 equilibrium of the native PGM1 contribution.
        shift = 3600.0 * self.pgm_kcat_s * pgm * ((one - 0.1 * six) / 0.080) / (
            1.0 + one / 0.080 + six / 0.080)
        make = (3600.0 * self.ugp_kcat_s * ugp * saturation(one, 0.404)
                * saturation(triphos, 0.917))
        if ppi_mM is not None:
            # Reversible UGP2. Hansen et al., as summarized in
            # doi:10.1038/sj.bjp.0702654, give forward Keq 0.29–0.34. The product half-points
            # are assumed. This option requires a physical PPi pool and
            # its signed debit in the caller. Default PPi is hydrolyzed.
            glc = max(0.0, udp_glc_u) / 1000.0
            ppi = max(0.0, ppi_mM)
            a, b, c, d = one / 0.404, triphos / 0.917, glc / 0.100, ppi / 0.100
            make = (3600.0 * self.ugp_kcat_s * ugp
                    * (a * b - glc * ppi / (0.32 * 0.404 * 0.917))
                    / ((1.0 + a) * (1.0 + b) + c + d + c * d))
        adp = 0.05 * max(0.0, adp_mM)
        ump = max(0.0, ump_u) / 1000.0
        udp = max(0.0, udp_u) / 1000.0
        phosphorylate = reversible_transfer(
            cmpk, 3600.0 * self.cmpk_kcat_s,
            (max(0.0, atp_mM), ump, adp, udp), (0.020, 0.100, 0.050, 0.100), 1.0)
        hydrolyze = (self.nt5c3a_kcat_h * nt * ump /
                     (0.320 * (1.0 + 0.080 / 0.160) + ump))
        cmp_charge = cmp_hydrolysis = 0.0
        if (cmp_mM is None) != (cdp_mM is None):
            raise ValueError("Supply both CMP and CDP for shared CMPK1 occupancy")
        if cmp_mM is not None:
            a, d = max(0.0, atp_mM) / 0.020, adp / 0.050
            u, v = ump / 0.100, udp / 0.100
            c, t = max(0.0, cmp_mM) / 0.100, max(0.0, cdp_mM) / 0.100
            den = 1.0 + a + d + u + v + c + t + a * (u + c) + d * (v + t)
            capacity = cmpk * 3600.0 * self.cmpk_kcat_s
            phosphorylate = capacity * (a * u - 2.5 * d * v) / den
            cmp_charge = capacity * (a * c - 2.5 * d * t) / den
            # CMP and UMP compete at the same NT5C3A site.
            nt_den = 1.0 + ump / 0.320 + max(0.0, cmp_mM) / 0.160
            hydrolyze = self.nt5c3a_kcat_h * nt * (ump / 0.320) / nt_den
            cmp_hydrolysis = (self.nt5c3a_kcat_h * nt
                              * (max(0.0, cmp_mM) / 0.160) / nt_den)
        recovered = self.rna_recovery * max(0.0, decay_u_fmol_h)
        store = max(0.0, store_fmol_h)
        release = max(0.0, release_fmol_h)
        polymerize = max(0.0, rna_u_fmol_h)
        # The shared galactose owner already dilutes UDP-glucose, UDP
        # and UMP. Only dilute the two stocks owned here.
        dstate = np.array((release - shift - make - growth_h * g1p,
                           udp_charge_fmol_h - make - polymerize - growth_h * utp))
        to_u = 1000.0 / vol
        d_glc = make - store
        d_udp = store - udp_charge_fmol_h + phosphorylate
        supply = self.ump_supply_fmol_h if ump_supply_fmol_h is None else ump_supply_fmol_h
        d_ump = supply + recovered - phosphorylate - hydrolyze
        return UridineFlux(
            dstate, shift, d_glc * to_u, d_udp * to_u, d_ump * to_u,
            phosphorylate + udp_charge_fmol_h, {
                "uridine_g1p_fmol": g1p,
                "uridine_utp_mM": triphos,
                "uridine_pgm_to_g6p_fmol_h": shift,
                "uridine_ugp2_fmol_h": make,
                "uridine_cmpk1_fmol_h": phosphorylate,
                "uridine_ndpk_fmol_h": udp_charge_fmol_h,
                "uridine_ump_hydrolysis_fmol_h": hydrolyze,
                "uridine_ump_supply_fmol_h": supply,
                "uridine_rna_used_fmol_h": polymerize,
                "uridine_rna_recovered_fmol_h": recovered,
                "uridine_ppi_fmol_h": make,
                "uridine_balance_fmol_h": float(dstate[1] + d_glc + d_udp + d_ump
                    + growth_h * utp - (supply + recovered
                    - hydrolyze - polymerize)),
                "uridine_carbon_residual_fmol_h": float(dstate[0] + shift + make
                    + growth_h * g1p - release),
            }, cmp_charge, cmp_hydrolysis, hydrolyze)
