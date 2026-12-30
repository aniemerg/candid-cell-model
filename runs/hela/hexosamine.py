"""Finite cytosolic hexosamine synthesis and GlcNAc salvage.

GFPT1/2 split nitrogen from glutamine onto the F6P fraction of the live
combined G6P/F6P pool. GNPNAT1 transfers the acetyl carbons from shared
acetyl-CoA. PGM3 and UAP1 deliver UDP-GlcNAc to the existing Golgi/ER
inventory and return one PPi for each UTP spent. NAGK salvages free
GlcNAc without an additional glutamine or acetyl-CoA debit. AMDHD2 and
GNPDA1/2 return acetyl carbon and F6P respectively to their destinations.

Native donors are l10_gfpt1, l06_amdhd2, l08_uap1, l09_hexb and
l10_gnpda1/2. Existing protein stocks and turnover supply each catalyst.
UAP1 uses the forward regime at low free PPi, with pyrophosphatase
buffering outside this module. Mg and constitutive AMDHD2 zinc loading
are absorbed into active enzyme availability. Ammonium and deacetylated
acetate are emitted as explicit fluxes rather than fixed local reserves.
"""

from dataclasses import dataclass, fields
import math

import numpy as np


GENES = (
    ("GFPT1", "Q06210"), ("GFPT2", "O94808"), ("GNPNAT1", "Q96EK6"),
    ("PGM3", "O95394"), ("UAP1", "Q16222"), ("NAGK", "Q9UJ70"),
    ("AMDHD2", "Q9Y303"), ("GNPDA1", "P46926"), ("GNPDA2", "Q8TDQ7"),
)
STAGES = ("glcn_6p_fmol", "glcnac_6p_fmol", "glcnac_1p_fmol", "salvage_glcnac_fmol")
INDEX = {name: i for i, name in enumerate(STAGES)}
CARBONS = np.array([6.0, 8.0, 8.0, 8.0])


@dataclass(frozen=True)
class Parameters:
    # `metabolism.Parameters` uses Choe et al. Data S1
    # (doi:10.1016/j.bpj.2025.03.037) for the paired 0.0815 and 0.0716 mM
    # pools. Assume their reference F6P fraction stays in rapid equilibrium.
    f6p_fraction: float = 0.0716 / (0.0815 + 0.0716)
    # Scenario starts in mM in cytosolic water. No measured intermediate
    # stock is assigned to these HeLa cohorts.
    glcn_6p_mM: float = 0.015
    glcnac_6p_mM: float = 0.030
    glcnac_1p_mM: float = 0.0005
    salvage_glcnac_mM: float = 0.0
    # An effective 25% of the two ER GlcNAc residues in intrinsically
    # retired glycoproteins reaches cytosol as individual free sugars.
    # Donor l09_hexb supports the release route, not this recovery fraction.
    er_glcnac_recovery: float = 0.25
    # Effective cycles per accessible site/hour. Chosen to put nominal
    # supply near the scale of the local glycan demand plus UDP-GlcNAc
    # dilution. They absorb pathway access, regulation and assay transfer.
    gfpt_turnover_h: float = 52.0
    gnpnat_turnover_h: float = 100.0
    pgm3_turnover_h: float = 150.0
    uap1_turnover_h: float = 150.0
    nagk_turnover_h: float = 120.0
    amdhd2_dimer_turnover_h: float = 55.0
    gnpda1_turnover_h: float = 50.0
    gnpda2_turnover_h: float = 30.0
    pgm3_eq_1p_to_6p: float = 0.10

    def __post_init__(self):
        values = (getattr(self, field.name) for field in fields(self))
        if not all(math.isfinite(value) and value >= 0.0 for value in values):
            raise ValueError("Require finite nonnegative hexosamine amounts and rates")
        if max(self.f6p_fraction, self.er_glcnac_recovery) > 1.0 or self.pgm3_eq_1p_to_6p <= 0.0:
            raise ValueError("Require fractions in [0, 1] and positive PGM3 equilibrium ratio")


@dataclass(frozen=True)
class HexosamineFlux:
    dstate_h: np.ndarray
    hexose_phosphate_fmol_h: float  # signed change of the shared G6P/F6P pool
    glutamine_fmol_h: float  # consumption, returned equimolar as glutamate
    acetyl_coa_fmol_h: float
    coa_fmol_h: float
    utp_fmol_h: float
    udp_glcnac_u_h: float
    atp_to_adp_fmol_h: float
    ppi_released_fmol_h: float
    ammonium_fmol_h: float
    acetate_fmol_h: float
    # Carbon boundary fluxes in fmol C/cell/h. The first two debit distinct
    # upstream owners. Recovered carbon is a transfer from retired glycans.
    hexose_carbon_diverted_fmol_h: float
    acetyl_carbon_diverted_fmol_h: float
    recovered_carbon_fmol_h: float
    udp_glcnac_carbon_fmol_h: float  # the eight sugar carbons, independent of uridine
    acetate_carbon_fmol_h: float
    carbon_diluted_fmol_h: float
    readouts: dict[str, float]


def _sat(concentration, half):
    return concentration / (concentration + half)


class Hexosamine:
    stages = STAGES
    size = len(STAGES)

    def __init__(self, cytosol_pl, parameters=Parameters(), *, hexose_pl=None):
        if hexose_pl is None:
            hexose_pl = cytosol_pl
        if not all(math.isfinite(volume) and volume > 0.0 for volume in (cytosol_pl, hexose_pl)):
            raise ValueError("Require positive cytosolic and combined hexose phosphate water volumes")
        self.p = parameters
        self.cytosol_pl = cytosol_pl
        self.hexose_pl = hexose_pl
        self.fmol_per_u = cytosol_pl / 1000.0

    def initial(self):
        p = self.p
        return self.cytosol_pl * np.array((p.glcn_6p_mM, p.glcnac_6p_mM,
                                           p.glcnac_1p_mM, p.salvage_glcnac_mM))

    def recover_from_er(self, er_glycan_retired_u_h):
        """Return free GlcNAc arriving from intrinsic ER-glycan retirement."""
        return 2.0 * self.p.er_glcnac_recovery * self.fmol_per_u * max(0.0, er_glycan_retired_u_h)

    @staticmethod
    def carbon_fmol(state):
        """Carbon atoms held in the four local sugar stocks, in fmol C/cell."""
        return float(CARBONS @ state)

    def flux(self, state, *, active_u, hexose_phosphate_fmol, glutamine_mM,
             acetyl_coa_fmol, utp_fmol, udp_glcnac_u, atp_mM, growth_h,
             recovered_glcnac_fmol_h=0.0):
        p = self.p
        pool = np.maximum(0.0, state)
        glcn6, glcnac6, glcnac1, glcnac = pool / self.cytosol_pl
        f6p = p.f6p_fraction * max(0.0, hexose_phosphate_fmol) / self.hexose_pl
        glutamine = max(0.0, glutamine_mM)
        acetyl_coa = max(0.0, acetyl_coa_fmol) / self.cytosol_pl
        utp = max(0.0, utp_fmol) / self.cytosol_pl
        donor = max(0.0, udp_glcnac_u) / 1000.0
        atp = max(0.0, atp_mM)
        recovered = max(0.0, recovered_glcnac_fmol_h)
        enzyme = {gene: self.fmol_per_u * max(0.0, active_u.get(gene, 0.0)) for gene, _ in GENES}

        # l10_gfpt1. Reconstituted human apparent half-points in mM,
        # PMID 32019926 and PMID 35229715. The same UDP-GlcNAc inhibits
        # both rates, with isoform-specific IC50. Count assembled chains
        # as catalytic site equivalents (GFPT2 tetramer, PMID 33303629).
        amidation1 = (p.gfpt_turnover_h * enzyme["GFPT1"] * _sat(f6p, 0.08)
                      * _sat(glutamine, 1.1) / (1.0 + donor / 0.057))
        amidation2 = (p.gfpt_turnover_h * enzyme["GFPT2"] * _sat(f6p, 0.29)
                      * _sat(glutamine, 0.50) / (1.0 + donor / 0.3673))
        amidation = amidation1 + amidation2
        # Human GNPNAT1 AcCoA Km 26 µM (PMID 18601654). 0.10 mM
        # GlcN-6-P half-point is assumed; count one effective site per chain.
        acetyl = p.gnpnat_turnover_h * enzyme["GNPNAT1"] * _sat(glcn6, 0.10) * _sat(acetyl_coa, 0.026)

        # PGM3 is a Mg-dependent reversible mutase (R-HSA-446185).
        # Both the 0.25 mM GlcNAc-6P scale and 1P/6P equilibrium are assumptions.
        six = glcnac6 / 0.25
        one = glcnac1 / (0.25 * p.pgm3_eq_1p_to_6p)
        mutase = p.pgm3_turnover_h * enzyme["PGM3"] * (six - one) / (1.0 + six + one)
        # Human AGX2 apparent Km 6 µM GlcNAc-1P and 49 µM UTP
        # (Peneff et al. 2001, cross-tabulated in PMC3888555 Table 1).
        # Use a single effective capacity for the unmeasured AGX isoform mix.
        activate = p.uap1_turnover_h * enzyme["UAP1"] * _sat(glcnac1, 0.006) * _sat(utp, 0.049)

        # Human NAGK-dependent GlcNAc salvage (doi:10.7554/eLife.62644).
        # Assume half-points of 0.05 mM GlcNAc and 0.10 mM ATP.
        salvage = p.nagk_turnover_h * enzyme["NAGK"] * _sat(glcnac, 0.050) * _sat(atp, 0.10)
        # AMDHD2 particles, one dimer per two chains (PMC8970586 and
        # native l06_amdhd2). Assume a 0.15 mM effective substrate midpoint.
        deacetyl = p.amdhd2_dimer_turnover_h * 0.5 * enzyme["AMDHD2"] * _sat(glcnac6, 0.15)
        # l10_gnpda1 measured allosteric states in human isoform 1
        # (PMID 21807125, pH 8, 30 C); preserve turnover ratios, with an
        # assumed 1 mM GlcNAc6P midpoint. GNPDA2 uses its distinct donor
        # midpoint and activation. Assume prompt ammonium removal, so
        # neither net route runs in reverse in this condition.
        effector = _sat(glcnac6, 1.0)
        deam1 = (p.gnpda1_turnover_h * enzyme["GNPDA1"]
                 * ((1.0 - effector) * (0.14 / 228.0) * _sat(glcn6, 0.27)
                    + effector * _sat(glcn6, 16.5)))
        deam2 = p.gnpda2_turnover_h * enzyme["GNPDA2"] * (1.0 + effector) * _sat(glcn6, 1.0)
        deaminate = deam1 + deam2

        dilution = growth_h * pool
        dstate = np.array((amidation + deacetyl - acetyl - deaminate,
                           acetyl + salvage - mutase - deacetyl,
                           mutase - activate, recovered - salvage)) - dilution
        net_hexose = deaminate - amidation
        hexose_carbon = -6.0 * net_hexose
        acetyl_carbon = 2.0 * acetyl
        recovered_carbon = 8.0 * recovered
        activated_carbon = 8.0 * activate
        acetate_carbon = 2.0 * deacetyl
        carbon_diluted = float(CARBONS @ dilution)

        return HexosamineFlux(
            dstate, net_hexose, amidation, -acetyl, acetyl, -activate, activate / self.fmol_per_u,
            salvage, activate, deaminate, deacetyl,
            hexose_carbon, acetyl_carbon, recovered_carbon, activated_carbon, acetate_carbon,
            carbon_diluted,
            {**{f"hbp_{name}": float(value) for name, value in zip(STAGES, pool, strict=True)},
             "hbp_f6p_mM": f6p,
             "hbp_gfpt1_fmol_h": amidation1,
             "hbp_gfpt2_fmol_h": amidation2,
             "hbp_gnpnat1_fmol_h": acetyl,
             "hbp_pgm3_fmol_h": mutase,
             "hbp_uap1_fmol_h": activate,
             "hbp_nagk_fmol_h": salvage,
             "hbp_amdhd2_fmol_h": deacetyl,
             "hbp_gnpda1_fmol_h": deam1,
             "hbp_gnpda2_fmol_h": deam2,
             "hbp_recovered_glcnac_fmol_h": recovered,
             "hbp_hexose_carbon_diverted_fmol_h": hexose_carbon,
             "hbp_acetyl_carbon_diverted_fmol_h": acetyl_carbon,
             "hbp_sugar_carbon_residual_fmol_h": float(CARBONS @ dstate) + activated_carbon
             + acetate_carbon + carbon_diluted - hexose_carbon - acetyl_carbon - recovered_carbon,
             "hbp_nitrogen_residual_fmol_h": float((dstate + dilution).sum())
             + activate + deaminate - amidation - recovered})
