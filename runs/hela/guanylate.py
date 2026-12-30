"""Cytosol-to-RNA guanylate supply on the shared HeLa clock.

This balance uses fmol per viable cell and hours. Concentrations in mM are
fmol divided by the reference volume in pL. Enzyme amounts arrive as active
chain equivalents in HeLa U, where 1 U = cytosol_pl amol. Cytosol and nucleus
share the soluble nucleotide pool here. RNA templates and protein chains
retain their existing owners. The coupled program routes the two cytosolic
elongation equivalents per residue through the GDP/GTP amounts here.
"""

from dataclasses import dataclass
import math
from typing import ClassVar

import numpy as np


GENES = (
    ("GMPS", "P49915"),
    ("GUK1", "Q16774"),
    ("NME1", "P15531"),
    ("NME2", "P22392"),
)
# ENCODE ENCSR000CPR HeLa-S3 whole-cell poly(A) RNA, GRCh38 GENCODE V29
# RSEM gene tables ENCFF068HUH and ENCFF217SNF. The Nagaraj estimate groups
# NME1/NME2 with their readthrough, so use the two uniquely assigned ENCODE
# rows as template estimates with a separate median decay assumption.
ENCODE_TEMPLATE_TPM = {
    "NME1": ("ENSG00000239672.7", 491.84, 527.05),
    "NME2": ("ENSG00000243678.11", 709.46, 690.20),
}
TEMPLATE_TPM = {gene: (first + second) / 2.0 for gene, (_, first, second) in ENCODE_TEMPLATE_TPM.items()}
STAGES = (
    "xmp_fmol",
    "gmp_fmol",
    "gdp_fmol",
    "gtp_fmol",
    "xmp_reserve_fmol",
    "net_rna_g_fmol",
    "unrecovered_rna_g_fmol",
    "ppi_fmol",
)
INDEX = {name: i for i, name in enumerate(STAGES)}


def saturation(value, half):
    return value / (half + value)


def reversible_transfer(enzyme, turnover_h, substrates, half_mM, equilibrium):
    """Convenience kinetics for ATP + acceptor ⇄ ADP + product.

    Both directions use one capacity with substrate and product occupancy.
    Weight the reverse term to obtain the given equilibrium quotient in
    physical concentrations. The reduced law lumps enzymatic intermediates.
    """
    atp, acceptor, adp, product = (s / k for s, k in zip(substrates, half_mM, strict=True))
    half_atp, half_acceptor, half_adp, half_product = half_mM
    forward = atp * acceptor
    reverse = adp * product
    reverse_weight = half_adp * half_product / (equilibrium * half_atp * half_acceptor)
    return (enzyme * turnover_h * (forward - reverse_weight * reverse)
            / (1.0 + atp + acceptor + adp + product + forward + reverse))


@dataclass(frozen=True)
class GuanylateFlux:
    dstate_h: np.ndarray
    atp_to_adp_fmol_h: float  # signed net GUK1 and NDPK transfers
    atp_to_amp_fmol_h: float
    glutamine_fmol_h: float  # one glutamate credited per glutamine consumed
    readouts: dict[str, float]
    udp_charge_fmol_h: float = 0.0  # separate ATP -> ADP debit for the uridine arm
    cdp_charge_fmol_h: float = 0.0  # separate ATP -> ADP debit for the cytidine arm


@dataclass(frozen=True)
class Guanylate:
    stages: ClassVar[tuple[str, ...]] = STAGES
    chemistry: bool = True
    # HPLC HeLa control, 0.9 ± 0.03 nmol per 10^6 cells in Table 3 of
    # doi:10.35248/2157-7064.21.12.451. Divide the whole-cell amount by
    # the 2.425 pL HeLa volume to get ~0.37 mM. Assume the same accessible
    # concentration in the smaller reference volume. Traut, PMID 7877593,
    # reports mammalian mean 0.468 ± 0.224 mM GTP across preparations.
    initial_gtp_mM: float = 0.37
    initial_gdp_mM: float = 0.04  # assumed near 10% of initial GTP
    initial_gmp_mM: float = 0.005  # within 1–30 µM from lymphocyte studies in PMC12297293
    initial_xmp_mM: float = 0.001  # assumed below GMPS Km in the supplied state

    # Effective upstream IMPDH and precursor supply, not extracellular
    # XMP membrane transport. At 580k RNAs, 2 kb and 25% G, renewal at
    # 0.028/h uses ~0.014 fmol G/h for growth. A ~0.03 fmol/h boundary
    # also covers free-pool dilution plus some unrecovered RNA. The finite
    # reserve is an assumed per-cell allotment for acute runs.
    initial_xmp_reserve_fmol: float = 0.60
    xmp_supply_fmol_h: float = 0.035
    xmp_reserve_half_fmol: float = 0.10
    rna_salvage_fraction: float = 0.9  # effective return of hydrolyzed RNA G as GMP
    # PMC3001896 Fig. 2E, 80 ± 10 µM for concordant changes to GTP, UTP
    # and CTP in permeabilized HeLa. Borrow this as a one-substrate
    # effective half-point and cap at the generous reference concentration.
    rna_gtp_half_mM: float = 0.080
    rna_reference_gtp_mM: float = 0.37
    # Borrow l10_ndpk_gdp's assumed free fraction of the exchangeable ADP
    # stock, motivated by rat tissues (Veech et al., PMID 36399 in JBC
    # 254:6538). Apply consistently to both kinase reverse directions.
    accessible_adp_fraction: float = 0.05

    # PMID 6698284, fractionated human fibroblast GMPS, apparent Km values
    # 4.9 µM XMP, 270 µM ATP, and 340 µM glutamine. As in l10_gmps,
    # use independent saturation with Mg and water supplied. The effective
    # catalytic rate of 0.1/s is assumed. The ammonia route remains native.
    gmps_turnover_h: float = 360.0
    # PMC12297293 Fig. 2c, human GUK1 at 150 mM KCl, 42/s turnover and
    # 23 µM apparent GMP midpoint. Equilibrium quotient 2.04 by NMR
    # Supplementary Fig. 17. ATP/ADP/GDP midpoints borrow 0.20/0.084/0.12
    # mM from yeast GMP kinase (PMID 8910414), used here as occupancy proxies.
    guk_turnover_h: float = 42.0 * 3600.0
    # l10_ndpk_gdp, PMID 9488696 and Reactome R-HSA-482619. Assume a common
    # effective 10/s for enzyme-bound phosphoryl transfer across active
    # NME1/2 subunits, consistent in scale with the human transient study.
    # Other NDP/NTP partners are absorbed into that effective capacity.
    nme_turnover_h: float = 10.0 * 3600.0
    # Native l06_eef1b and l06_eef2. eEF1A-dependent tRNA delivery
    # and eEF2 translocation use GTP (NCBI Bookshelf NBK9849). Use
    # the existing translator's two-equivalent convention per residue,
    # including end effects. Borrow an effective 20 µM half-point from
    # the NTP binding scale above. This is a scenario for exchange,
    # not a measured HeLa turnover or nucleotide affinity.
    elongation_gtp_half_mM: float = 0.020

    def elongation(self, state, cytosol_pl):
        half = self.elongation_gtp_half_mM
        factor = saturation(max(0., state[INDEX["gtp_fmol"]]) / cytosol_pl, half)
        return min(1., factor / saturation(self.rna_reference_gtp_mM, half))

    def __post_init__(self):
        if not all(math.isfinite(x) and x >= 0.0 for x in (
            self.initial_gtp_mM, self.initial_gdp_mM, self.initial_gmp_mM,
            self.initial_xmp_mM, self.initial_xmp_reserve_fmol, self.xmp_supply_fmol_h,
            self.gmps_turnover_h, self.guk_turnover_h, self.nme_turnover_h,
        )):
            raise ValueError("Guanylate amounts and rates must be finite and nonnegative")
        if not all(math.isfinite(x) and x > 0.0 for x in (
            self.rna_gtp_half_mM, self.rna_reference_gtp_mM, self.xmp_reserve_half_fmol, self.elongation_gtp_half_mM,
        )):
            raise ValueError("Guanylate reference and half-saturation amounts must be positive")
        if not 0.0 <= self.rna_salvage_fraction <= 1.0 or not 0.0 <= self.accessible_adp_fraction <= 1.0:
            raise ValueError("Guanylate recovery and accessibility fractions must lie in [0, 1]")

    def initial(self, cytosol_pl):
        return np.array((
            self.initial_xmp_mM * cytosol_pl,
            self.initial_gmp_mM * cytosol_pl,
            self.initial_gdp_mM * cytosol_pl,
            self.initial_gtp_mM * cytosol_pl,
            self.initial_xmp_reserve_fmol,
            0.0,
            0.0,
            0.0,
        ))

    def availability(self, state, cytosol_pl):
        """Factor to apply to new RNA production before composing its demand."""
        if not self.chemistry:
            return 1.0
        gtp = max(0.0, state[INDEX["gtp_fmol"]]) / cytosol_pl
        reference = saturation(self.rna_reference_gtp_mM, self.rna_gtp_half_mM)
        return min(1.0, saturation(gtp, self.rna_gtp_half_mM) / reference)

    def flux(
        self, state, *, active_u, atp_mM, adp_mM, glutamine_mM,
        rna_g_fmol_h, decay_g_fmol_h, growth_h, cytosol_pl,
        udp_mM=None, utp_mM=None, cdp_mM=None, ctp_mM=None, entry=None,
    ):
        """Return realized RNA exchange and stoichiometric ATP and Gln transfers."""
        xmp, gmp, gdp, gtp, reserve, _, _, ppi = state
        xmp_mM, gmp_mM, gdp_mM, gtp_mM = (max(0.0, s) / cytosol_pl for s in state[:4])
        amount_scale = self.chemistry * cytosol_pl / 1000.0  # U to fmol
        gmps, guk, nme1, nme2 = (amount_scale * max(0.0, active_u[gene]) for gene, _ in GENES)
        atp = max(0.0, atp_mM)
        adp = self.accessible_adp_fraction * max(0.0, adp_mM)
        glutamine = max(0.0, glutamine_mM)
        supply = self.chemistry * self.xmp_supply_fmol_h * saturation(max(0.0, reserve), self.xmp_reserve_half_fmol)

        # l10_gmps, RHEA:11680. Each reaction consumes the amide of one
        # glutamine and returns one glutamate, plus one AMP and one PPi.
        make = (gmps * self.gmps_turnover_h * saturation(xmp_mM, 0.0049)
                * saturation(atp, 0.270) * saturation(glutamine, 0.340))
        # GUK1 forward in l03_pde1a, reverse in l06_guk1, R-HSA-73788.
        gdp_charge = reversible_transfer(
            guk, self.guk_turnover_h, (atp, gmp_mM, adp, gdp_mM),
            (0.200, 0.023, 0.084, 0.120), 2.04,
        )
        # Reuse the pooled NDPK exchange of l10_ndpk_gdp. Assume unit
        # equilibrium on free nucleotides and illustrative NTP/NDP sites
        # with 20/50 µM half-points. Alternate directions share capacity.
        if (udp_mM is None) != (utp_mM is None):
            raise ValueError("Supply both UDP and UTP for shared NME occupancy")
        if (cdp_mM is None) != (ctp_mM is None):
            raise ValueError("Supply both CDP and CTP for shared NME occupancy")
        # The two NDP clients compete for the same sites when uridine is
        # enabled. Match the original single-client denominator when absent.
        a, d, g, t = atp / 0.020, adp / 0.050, gdp_mM / 0.050, gtp_mM / 0.020
        u = 0.0 if udp_mM is None else max(0.0, udp_mM) / 0.050
        v = 0.0 if utp_mM is None else max(0.0, utp_mM) / 0.020
        c = 0.0 if cdp_mM is None else max(0.0, cdp_mM) / 0.050
        w = 0.0 if ctp_mM is None else max(0.0, ctp_mM) / 0.020
        den = 1.0 + a + d + g + t + u + v + c + w + a * (g + u + c) + d * (t + v + w)
        nme_capacity = (nme1 + nme2) * self.nme_turnover_h
        gtp_charge = nme_capacity * (a * g - d * t) / den
        utp_charge = nme_capacity * (a * u - d * v) / den
        ctp_charge = nme_capacity * (a * c - d * w) / den

        # The existing RNA balance provides measured-in-state decay and
        # already applies availability to synthesis. `net_rna_g_fmol`
        # records a signed change relative to initially present RNA, with
        # the same dilution as the RNA in its own owner. PPi shares
        # this dilution. The caller adds the other sources and PPA1.
        polymerize = self.chemistry * rna_g_fmol_h
        decay = self.chemistry * decay_g_fmol_h
        recover = self.rna_salvage_fraction * decay
        external_xmp = entry.xmp_fmol_h if entry is not None else 0.
        external_gmp = entry.gmp_fmol_h if entry is not None else 0.
        ppi_h = make + polymerize + (entry.ppi_released_fmol_h if entry is not None else 0.)
        dilution = self.chemistry * growth_h
        dstate = np.array((
            supply + external_xmp - make,
            make + external_gmp + recover - gdp_charge,
            gdp_charge - gtp_charge,
            gtp_charge - polymerize,
            -supply,
            polymerize - decay,
            decay - recover,
            ppi_h,
        )) - dilution * state
        return GuanylateFlux(dstate, gdp_charge + gtp_charge, make, make, {
            **{f"guan_{name}": value for name, value in zip(STAGES, state, strict=True)},
            "guan_gtp_mM": gtp / cytosol_pl,
            "guan_gtp_availability": self.availability(state, cytosol_pl),
            "guan_xmp_supply_fmol_h": supply + external_xmp,
            "guan_gmp_salvage_fmol_h": external_gmp,
            "guan_gmps_fmol_h": make,
            "guan_guk1_fmol_h": gdp_charge,
            "guan_ndpk_fmol_h": gtp_charge,
            "guan_competing_udp_charge_fmol_h": utp_charge,
            "guan_competing_cdp_charge_fmol_h": ctp_charge,
            "guan_rna_g_used_fmol_h": polymerize,
            "guan_decay_gmp_fmol_h": recover,
            "guan_ppi_released_fmol_h": ppi_h,
            "guan_purine_residual_fmol_h": float(dstate[:-1].sum() + dilution * (state.sum() - ppi)
                                                - external_xmp - external_gmp),
        }, utp_charge, ctp_charge)
