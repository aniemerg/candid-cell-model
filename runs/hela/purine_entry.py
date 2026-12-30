"""Physical salvage and IMP oxidation upstream of HeLa guanylate synthesis.

Amounts are fmol per living cell and hazards are per hour. Enzymes enter
as active chain equivalents in HeLa U, where 1 U is cytosol_pl amol. The
running cell owns XMP, GMP, the adenylates and free NAD(H). This module
only returns net fluxes into those balances.

The effective entry boundaries deliver inosine and guanosine to the
cytosol. These fluxes absorb medium supply and transport. A separate
R5P boundary absorbs unmodeled pentose phosphate production. The
boundaries can supply long runs without a concentration clamp. The
queuine model contributes its instantaneous guanine and R5P release
in addition to these boundaries.
"""

from dataclasses import dataclass
import math
from typing import ClassVar

import numpy as np


GENES = (
    ("IMPDH1", "P20839"),
    ("IMPDH2", "P12268"),
    ("HPRT1", "P00492"),
    ("PNP", "P00491"),
    ("PRPS1", "P60891"),
    ("PRPS2", "P11908"),
    ("PGM2", "Q96G03"),
    ("NT5C2", "P49902"),
)
STAGES = (
    "inosine_fmol", "guanosine_fmol", "hypoxanthine_fmol", "guanine_fmol",
    "ribose_1p_fmol", "ribose_5p_fmol", "prpp_fmol", "imp_fmol",
)
INDEX = {name: i for i, name in enumerate(STAGES)}
RINGS = np.array((1, 1, 1, 1, 0, 0, 0, 1))
CARBON = np.array((10, 10, 5, 5, 5, 5, 5, 10))


def saturation(value, half):
    return value / (half + value)


@dataclass(frozen=True)
class PurineEntryFlux:
    dstate_h: np.ndarray
    xmp_fmol_h: float
    gmp_fmol_h: float  # signed net salvage minus guanosine release
    atp_to_amp_fmol_h: float
    nadh_formed_fmol_h: float  # equal debit from oxidized NAD
    ppi_released_fmol_h: float
    pi_boundary_fmol_h: float  # positive from the module into buffered Pi
    readouts: dict[str, float]


@dataclass(frozen=True)
class PurineEntry:
    """Competing purine salvage clients with one PRPP and PNP substrate pool."""

    stages: ClassVar[tuple[str, ...]] = STAGES
    # Scenario inputs near the earlier acute XMP boundary, bounded by
    # finite enzyme capacities. See guanylate.Guanylate for the earlier
    # demand estimate. No HeLa-S3 medium purine flux has been fitted.
    inosine_input_fmol_h: float = 0.045
    guanosine_input_fmol_h: float = 0.005
    r5p_input_fmol_h: float = 0.006
    # Cytosolic Pi is buffered in HeLa's lower glycolysis. Use one
    # effective 1 mM Pi for PNP phosphorolysis and PRPS activation.
    pi_mM: float = 1.0
    # Replaceable exports/other consumers outside this projection.
    nucleoside_exit_h: float = 0.03
    base_exit_h: float = 0.06
    r5p_exit_h: float = 0.08
    # Illustrative small cytosolic pools in STAGES order, in mM.
    # These are approximate starting loads, separate from the boundaries.
    start_mM: tuple[float, ...] = (0.016, 0.002, 0.004, 0.001, 0.012, 0.012, 0.010, 0.002)

    # PMID 7903306 purified recombinant human tetramers at 37 C:
    # kcat 1.5/1.3 s^-1, Km(IMP) 18/9.3 µM and Km(NAD+) 46/32 µM.
    # Keep the isoform measurements in ratio. The reduced capacity
    # factor represents the in-cell rate transferred from this assay
    # (Mg, K, crowding and other unavailable activity determinants).
    # It is a scenario assumption, separate from active chain delivery.
    impdh_assay_rate_fraction: float = 0.04
    # The same experiment identifies both products as inhibitors. Use
    # shared, assumed half-points and nondepleting inhibition. ATP
    # antagonizes GTP binding, following PMIDs 26558346 and 31999252.
    impdh_xmp_inhibition_mM: float = 0.010
    impdh_nadh_inhibition_mM: float = 0.020
    impdh_gtp_half_mM: float = 0.150
    impdh_atp_relief_mM: float = 0.500

    # The remaining plateaus are assumed effective cell rates. They
    # absorb unknown intracellular saturation and assay-to-cell transfer
    # while putting each step on the same precursor-throughput scale.
    pnp_turnover_h: float = 120.0
    pgm2_turnover_h: float = 360.0
    prps_turnover_h: float = 180.0
    hprt_turnover_h: float = 110.0
    nt5c2_turnover_h: float = 30.0

    def __post_init__(self):
        amounts = (
            self.inosine_input_fmol_h, self.guanosine_input_fmol_h, self.r5p_input_fmol_h,
            self.pi_mM, self.nucleoside_exit_h, self.base_exit_h, self.r5p_exit_h,
            self.impdh_assay_rate_fraction, self.pnp_turnover_h, self.pgm2_turnover_h,
            self.prps_turnover_h, self.hprt_turnover_h, self.nt5c2_turnover_h, *self.start_mM,
        )
        half_points = (
            self.impdh_xmp_inhibition_mM, self.impdh_nadh_inhibition_mM,
            self.impdh_gtp_half_mM, self.impdh_atp_relief_mM,
        )
        if len(self.start_mM) != len(STAGES) or not all(math.isfinite(x) and x >= 0 for x in amounts):
            raise ValueError("Expected finite nonnegative purine entry amounts and rates")
        if not all(math.isfinite(x) and x > 0 for x in half_points):
            raise ValueError("Expected finite positive IMPDH feedback half-points")

    def initial(self, cytosol_pl):
        if not math.isfinite(cytosol_pl) or cytosol_pl <= 0:
            raise ValueError("Expected a positive cytosolic volume")
        return cytosol_pl * np.asarray(self.start_mM, dtype=float)

    def flux(
        self, state, *, active_u, atp_mM, adp_mM, nad_mM, gtp_mM,
        xmp_mM, gmp_mM, growth_h, cytosol_pl, nadh_mM=0.0, g6p_mM=0.0,
        released_guanine_fmol_h=0.0, released_r5p_fmol_h=0.0,
    ):
        """Return fmol/cell/h and one carbon balance for this entry boundary."""
        positive = np.maximum(state, 0.0)
        inosine, guanosine, hypoxanthine, guanine, r1p, r5p, prpp, imp = positive / cytosol_pl
        impdh1, impdh2, hprt, pnp, prps1, prps2, pgm2, nt5c2 = (
            max(0.0, active_u[gene]) * cytosol_pl / 1000.0 for gene, _ in GENES
        )
        atp, adp, nad, nadh, gtp, xmp, gmp, g6p = (
            max(0.0, v) for v in (atp_mM, adp_mM, nad_mM, nadh_mM, gtp_mM,
                                  xmp_mM, gmp_mM, g6p_mM)
        )
        q_guanine = max(0.0, released_guanine_fmol_h)
        q_r5p = max(0.0, released_r5p_fmol_h)

        # RHEA:13233 and donor l01_pnp/l09_ada2. PMCID PMC4568649
        # reports apparent guanosine Km 92 µM for light human PNP.
        # Assume 60 µM inosine, 0.5 mM Pi, 0.1 mM R1P and base
        # half-points of 20 and 10 µM. Both nucleosides compete for
        # one active-site pool, as do reversible rebuilds. Retain
        # the donor's twofold reverse weight at equal site loading.
        inosine_weight, guanosine_weight = inosine / 0.060, guanosine / 0.092
        hypoxanthine_weight, guanine_weight = hypoxanthine / 0.020, guanine / 0.010
        phosphate_weight, ribose_weight = self.pi_mM / 0.50, r1p / 0.10
        role_forward = phosphate_weight * (inosine_weight + guanosine_weight)
        role_reverse = ribose_weight * (hypoxanthine_weight + guanine_weight)
        occupancy = (
            1.0 + inosine_weight + guanosine_weight + phosphate_weight
            + hypoxanthine_weight + guanine_weight + ribose_weight + role_forward + role_reverse
        )
        pnp_pool = pnp * self.pnp_turnover_h / occupancy
        split_ino = pnp_pool * (inosine_weight * phosphate_weight - 2.0 * hypoxanthine_weight * ribose_weight)
        split_guo = pnp_pool * (guanosine_weight * phosphate_weight - 2.0 * guanine_weight * ribose_weight)

        # PMID 17804405, human erythrocyte purification and recombinant
        # PGM2, supports >10x pentose over hexose catalytic efficiency.
        # As in l05_pgm2, use 12x selectivity and tenfold R5P direction
        # bias. The 20 µM half scale is assumed. Existing G6P affects
        # occupancy only since the native carbon module owns net hexose
        # exchange, including the glycogen contribution.
        r1_weight, r5_weight = r1p / 0.020, r5p / 0.020
        pentose = (pgm2 * self.pgm2_turnover_h * (r1_weight - 0.1 * r5_weight)
                   / (1.0 + r1_weight + r5_weight + g6p / 0.240))

        # PRPS1, human recombinant PMID 7593598 Table II: ATP and
        # R5P Km 23 and 54 µM. PRPS2, human assay PMID 40295500:
        # 317.5 and 36.6 µM. Pi activates both. Borrow the donor's
        # stronger ADP restraint on PRPS1, using 0.05 of exchangeable
        # ADP as accessible and an assumed 50 µM inhibition scale.
        # Both share the same ATP and R5P, and every PRPP gives an AMP.
        pi_gate = saturation(self.pi_mM, 0.20)
        prps1_rate = (
            prps1 * saturation(atp, 0.023) * saturation(r5p, 0.054)
            / (1.0 + 0.05 * adp / 0.050)
        )
        prps2_rate = prps2 * saturation(atp, 0.3175) * saturation(r5p, 0.0366)
        activate = self.prps_turnover_h * pi_gate * (prps1_rate + prps2_rate)

        # Human HPRT1 Table 2, doi:10.1111/j.1742-4658.2010.07897.x:
        # apparent Km 3.9 and 9.9 µM for Hx and G at 1 mM PRPP.
        # The 15 µM PRPP half-point and 2x GMP branch plateau are
        # assumptions. doi:10.1021/bi9616007 shows faster GMP release
        # and favorable forward equilibrium. Use reported human IMP/GMP
        # dissociation scales (61 and 7.1 µM) as occupancy proxies.
        hyp_weight, gua_weight = hypoxanthine / 0.0039, guanine / 0.0099
        hprt_pool = (hprt * self.hprt_turnover_h * saturation(prpp, 0.015)
                     / (1.0 + hyp_weight + gua_weight + imp / 0.061 + gmp / 0.0071))
        salvage_imp = hprt_pool * hyp_weight
        salvage_gmp = 2.0 * hprt_pool * gua_weight
        ppi = salvage_imp + salvage_gmp

        adenine_relief = 1.0 + atp / self.impdh_atp_relief_mM
        guanine_feedback = adenine_relief / (adenine_relief + gtp / self.impdh_gtp_half_mM)
        product_feedback = 1.0 / (
            1.0 + xmp / self.impdh_xmp_inhibition_mM + nadh / self.impdh_nadh_inhibition_mM
        )
        impdh_scale = 3600.0 * self.impdh_assay_rate_fraction * guanine_feedback * product_feedback
        oxidation1 = impdh_scale * impdh1 * 1.5 * saturation(imp, 0.018) * saturation(nad, 0.046)
        oxidation2 = impdh_scale * impdh2 * 1.3 * saturation(imp, 0.0093) * saturation(nad, 0.032)
        xmp_h = oxidation1 + oxidation2

        # l10_nt5c2, human PMID 1659319: ATP-activated apparent IMP
        # Km 20 µM borrowed as hydrolysis proxy. Use the same scale
        # for GMP by assumption, weaker XMP occupancy as in the donor,
        # and an assumed 0.1 mM ATP signal midpoint. ATP is retained.
        load = 0.020 + imp + gmp + 0.25 * xmp
        nucleotide_pool = nt5c2 * self.nt5c2_turnover_h * saturation(atp, 0.10) / load
        release_ino = nucleotide_pool * imp
        release_guo = nucleotide_pool * gmp
        gmp_h = salvage_gmp - release_guo

        exiting = positive * np.array((
            self.nucleoside_exit_h, self.nucleoside_exit_h,
            self.base_exit_h, self.base_exit_h, 0, self.r5p_exit_h, 0, 0,
        ))
        reaction = np.array((
            self.inosine_input_fmol_h - split_ino + release_ino,
            self.guanosine_input_fmol_h - split_guo + release_guo,
            split_ino - salvage_imp,
            q_guanine + split_guo - salvage_gmp,
            split_ino + split_guo - pentose,
            self.r5p_input_fmol_h + q_r5p + pentose - activate,
            activate - ppi,
            salvage_imp - xmp_h - release_ino,
        )) - exiting
        dilution = growth_h * state
        dstate = reaction - dilution

        # Q releases a 5-C purine base and a 5-C sugar phosphate in
        # separate reactions. Nucleosides and monophosphates each carry
        # 10 C. ATP→AMP transfers phosphate with its adenine and ribose
        # retained in the existing adenylates. No G6P debit is added for
        # the independent pentose phosphate boundary.
        ring_input = self.inosine_input_fmol_h + self.guanosine_input_fmol_h + q_guanine
        carbon_input = 10.0 * (self.inosine_input_fmol_h + self.guanosine_input_fmol_h) + (
            5.0 * (q_guanine + q_r5p + self.r5p_input_fmol_h)
        )
        ring_out = xmp_h + gmp_h + RINGS @ exiting
        carbon_out = 10.0 * (xmp_h + gmp_h) + CARBON @ exiting
        pi_boundary = release_ino + release_guo - split_ino - split_guo
        return PurineEntryFlux(dstate, xmp_h, gmp_h, activate, xmp_h, ppi, pi_boundary, {
            **{f"purine_{name}": float(value) for name, value in zip(STAGES, state, strict=True)},
            "purine_queuine_guanine_fmol_h": q_guanine,
            "purine_queuine_r5p_fmol_h": q_r5p,
            "purine_pnp_inosine_fmol_h": split_ino,
            "purine_pnp_guanosine_fmol_h": split_guo,
            "purine_pgm2_fmol_h": pentose,
            "purine_prps_fmol_h": activate,
            "purine_hprt_imp_fmol_h": salvage_imp,
            "purine_hprt_gmp_fmol_h": salvage_gmp,
            "purine_impdh1_xmp_fmol_h": oxidation1,
            "purine_impdh2_xmp_fmol_h": oxidation2,
            "purine_net_gmp_fmol_h": gmp_h,
            "purine_atp_to_amp_fmol_h": activate,
            "purine_nadh_formed_fmol_h": xmp_h,
            "purine_ppi_fmol_h": ppi,
            "purine_pi_boundary_fmol_h": pi_boundary,
            "purine_ring_input_fmol_h": ring_input,
            "purine_ring_other_exit_fmol_h": float(RINGS @ exiting),
            "purine_ring_dilution_fmol_h": float(RINGS @ dilution),
            "purine_carbon_input_fmol_h": carbon_input,
            "purine_carbon_other_exit_fmol_h": float(CARBON @ exiting),
            "purine_carbon_dilution_fmol_h": float(CARBON @ dilution),
            "purine_ring_residual_fmol_h": float(RINGS @ reaction + ring_out - ring_input),
            "purine_carbon_residual_fmol_h": float(CARBON @ reaction + carbon_out - carbon_input),
        })
