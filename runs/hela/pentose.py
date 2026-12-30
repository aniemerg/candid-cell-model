"""Oxidative and reversible nonoxidative pentose phosphate reactions.

Amounts are fmol/cell, rates fmol/cell/h, concentrations mM. R5P belongs to
purine_entry.py. The hexose and triose owners receive signed transfers.
NADP(H) is separate from the free NAD(H) pool. The last state records the
change in the latter's total due to NAD kinase and cofactor turnover. The
caller adds it to the existing total when calculating oxidized NAD and adds
the reduced return to its NADH derivative.

Human recombinant WT G6PD in PMC4881603, Table 2, has kcat 233/s,
Km(G6P) 38 µM and Km(NADP) 6 µM. Product inhibition uses the 17.1 µM
NADPH Ki in donor l10_pgls (PMID 11311853, human placenta). PGLS
hydrolyzes the delta lactone, with spontaneous hydrolysis in parallel.
The 1.5 min spontaneous half-time is one estimate in the human
erythrocyte literature, doi:10.1111/j.1432-1033.1985.tb09031.x.
PGLS kcat 10/s and Km 0.05 mM are assumed. Gamma-lactone trapping is
omitted. PGD turnover 20/s and 0.05/0.02 mM substrate/cofactor
midpoints are replaceable estimates for the human enzyme.

RPIA/RPE equilibrium ratios R5P/Ru5P = 1.20 and Xu5P/Ru5P = 1.48
are borrowed from rat liver (PMIDs 3079759 and 3826613), as in the
native reactions. Turnovers 100/s and 50/s and 0.1 mM half-points are
assumed. The reversible TKT/TALDO reactions use the donor equilibrium
ratios 0.48 and 29.7 for the two TKT transfers and 0.37 for TALDO
(PMID 3079759). Their 10/s and 5/s turnovers and 0.1 mM binding
scales are estimates. TKT uses one shared site pool and assumes
sufficient thiamine diphosphate and Mg. The F6P/GAP inputs come from
the existing carbon pools. No new carbon or ATP is produced here.

PMC5555402 measured free cytosolic NADPH 3.1 ± 0.3 µM in HeLa with
iNap. Free NADP 0.3 µM and tenfold exchangeable buffering are assumptions.
NADK replenishes NADP from NAD and ATP. Its effective capacity is
calibrated to replacement of a small reference pool, with assumed
first-order cofactor turnover and product inhibition. NADP and NADPH
turnover return NAD and NADH respectively through an effective
phosphatase boundary. The corresponding transfers are reported.
Other NADPH consumers and producers, including GSR, are supplied as
actual rates by their owners. No implicit GSR is added here.
"""

from dataclasses import dataclass
import math
from typing import ClassVar

import numpy as np


GENES = (
    ("G6PD", "P11413"), ("PGLS", "O95336"), ("PGD", "P52209"),
    ("RPIA", "P49247"), ("RPE", "Q96AT9"), ("TKT", "P29401"),
    ("TALDO1", "P37837"), ("NADK", "O95544"),
)
STAGES = ("lactone_fmol", "phosphogluconate_fmol", "ribulose_5p_fmol",
          "xylulose_5p_fmol", "sedoheptulose_7p_fmol", "erythrose_4p_fmol",
          "nadp_fmol", "nadph_fmol", "nad_total_adjust_fmol")
INDEX = {name: i for i, name in enumerate(STAGES)}


def sat(value, half):
    value = max(0., value)
    return value / (half + value)


@dataclass(frozen=True)
class PentoseFlux:
    dstate_h: np.ndarray
    g6p_fmol_h: float
    hexose_change_fmol_h: float
    triose_change_fmol_h: float
    r5p_fmol_h: float
    co2_fmol_h: float
    nad_to_nadp_fmol_h: float
    nadp_to_nad_fmol_h: float
    nadph_to_nadh_fmol_h: float
    atp_to_adp_fmol_h: float
    readouts: dict


@dataclass(frozen=True)
class Pentose:
    reference_u: dict
    cytosol_pl: float
    reference_growth_h: float = math.log(2.) / 24.67
    nonoxidative: bool = True
    nadp_buffer: float = 10.
    cofactor_loss_h: float = 0.05
    nadp_half_mM: float = 0.05  # effective total-pool feedback scale
    reference_nad_mM: float = 0.0498
    reference_atp_mM: float = 3.0

    stages: ClassVar[tuple[str, ...]] = STAGES
    free_nadph_ref_mM: ClassVar[float] = 0.0031
    free_nadp_ref_mM: ClassVar[float] = 0.0003

    def __post_init__(self):
        if (not all(math.isfinite(x) and x > 0 for x in
                    (self.cytosol_pl, self.nadp_buffer, self.nadp_half_mM,
                     self.reference_nad_mM, self.reference_atp_mM))
                or not all(math.isfinite(x) and x >= 0 for x in
                           (self.reference_growth_h, self.cofactor_loss_h))):
            raise ValueError("Invalid pentose reference quantities")

    @property
    def reference_nadp_total(self):
        return (self.free_nadph_ref_mM + self.free_nadp_ref_mM) * self.nadp_buffer * self.cytosol_pl

    def initial(self):
        # Small intermediate pools are scenario estimates in mM.
        vol = self.cytosol_pl
        return vol * np.array((0.005, 0.02, 0.01, 0.01, 0.02, 0.01,
                               self.free_nadp_ref_mM * self.nadp_buffer,
                               self.free_nadph_ref_mM * self.nadp_buffer, 0.))

    def nadph_mM(self, state):
        return max(0., state[INDEX["nadph_fmol"]]) / (self.cytosol_pl * self.nadp_buffer)

    def nadp_mM(self, state):
        return max(0., state[INDEX["nadp_fmol"]]) / (self.cytosol_pl * self.nadp_buffer)

    def flux(self, state, *, active_u, g6p_fmol, r5p_fmol, growth_h, nad_mM, atp_mM,
             gap_fmol=0., f6p_mM=0., nadph_use_fmol_h=0., nadph_supply_fmol_h=0.):
        """Return all shared-pool transfers in fmol/cell/h.

        The external NADPH use and supply transfer one equivalent to/from
        NADP. Callers must bound their own consumption by the available
        pool. The NADK ATP cost is gross, and both phosphatase returns
        transfer to the NAD(H) pool. Only the NADH return changes redox.
        """
        vol = self.cytosol_pl
        lact, pg, ru, xu, seven, four = (max(0., x) / vol for x in state[:6])
        nadp, nadph = self.nadp_mM(state), self.nadph_mM(state)
        g6, r5, gap, f6, nad, atp = (max(0., x) for x in
            (g6p_fmol / vol, r5p_fmol / vol, gap_fmol / vol, f6p_mM, nad_mM, atp_mM))
        g6pd, pgls, pgd, rpia, rpe, tkt, taldo, nadk = (
            max(0., active_u[g]) * vol / 1000. for g, _ in GENES)
        oxidize = (g6pd * 233. * 3600. * sat(g6, 0.038)
                   * nadp / (nadp + 0.006 * (1. + nadph / 0.0171)))
        hydrolyze = (pgls * 10. * 3600. * sat(lact, 0.05)
                     + math.log(2.) / 0.025 * max(0., state[0]))
        decarb = (pgd * 20. * 3600. * sat(pg, 0.05)
                  * nadp / (nadp + 0.020 * (1. + nadph / 0.0171)))
        isomerize = (rpia * 100. * 3600. * (ru / 0.1 - r5 / (0.1 * 1.20))
                     / (1. + ru / 0.1 + r5 / 0.1))
        epimerize = (rpe * 50. * 3600. * (ru / 0.1 - xu / (0.1 * 1.48))
                     / (1. + ru / 0.1 + xu / 0.1))
        first = second = transfer = 0.
        if self.nonoxidative:
            # Both TKT transfers compete for the same active chains. A
            # symmetric convenience denominator and the measured ratios
            # preserve each reaction's equilibrium under reversal.
            x, r, s, g, e, f = (v / 0.1 for v in (xu, r5, seven, gap, four, f6))
            den = 1. + x + r + s + g + e + f + x*r + s*g + x*e + f*g
            tkt_cap = tkt * 10. * 3600. / den
            first = tkt_cap * (x*r - 0.48*s*g)
            second = tkt_cap * (x*e - f*g / 29.7)
            transfer = (taldo * 5. * 3600. * (s*g - e*f / 0.37)
                        / (1. + s + g + e + f + s*g + e*f))

        total = max(0., state[6]) + max(0., state[7])
        ref_total = self.reference_nadp_total
        ref_enzyme = self.reference_u["NADK"]
        enzyme_factor = max(0., active_u["NADK"]) / ref_enzyme if ref_enzyme > 0 else 0.
        # Effective replacement of the exchangeable cofactor pool. The
        # substrate factors and product feedback retain live NAD/ATP use.
        nadk_rate = ((self.reference_growth_h + self.cofactor_loss_h) * ref_total
                     * enzyme_factor
                     * sat(nad, 0.2) / sat(self.reference_nad_mM, 0.2)
                     * sat(atp, 0.2) / sat(self.reference_atp_mM, 0.2)
                     * (1. + ref_total / (vol * self.nadp_half_mM))
                     / (1. + total / (vol * self.nadp_half_mM)))
        nad_return = self.cofactor_loss_h * max(0., state[6])
        nadh_return = self.cofactor_loss_h * max(0., state[7])
        use = max(0., nadph_use_fmol_h)
        supply = max(0., nadph_supply_fmol_h)
        # The correction is relative to the existing constant NAD(H)
        # total. Growth dilutes this signed correction with the cell.
        dstate = np.array((
            oxidize - hydrolyze,
            hydrolyze - decarb,
            decarb - isomerize - epimerize,
            epimerize - first - second,
            first - transfer,
            transfer - second,
            -oxidize - decarb + use - supply + nadk_rate - nad_return,
            oxidize + decarb - use + supply - nadh_return,
            -nadk_rate + nad_return + nadh_return,
        )) - growth_h * state
        r5_change = isomerize - first
        f6_change = second + transfer
        gap_change = first + second - transfer
        carbon_residual = (np.dot(dstate[:6] + growth_h * state[:6], (6., 6., 5., 5., 7., 4.))
                           - 6. * oxidize + decarb + 5. * r5_change
                           + 6. * f6_change + 3. * gap_change)
        return PentoseFlux(
            dstate, -oxidize, f6_change, gap_change, r5_change, decarb,
            nadk_rate, nad_return, nadh_return, nadk_rate, {
                "pentose_g6pd_fmol_h": oxidize,
                "pentose_pgls_fmol_h": hydrolyze,
                "pentose_pgd_fmol_h": decarb,
                "pentose_rpia_fmol_h": isomerize,
                "pentose_rpe_fmol_h": epimerize,
                "pentose_tkt_first_fmol_h": first,
                "pentose_tkt_second_fmol_h": second,
                "pentose_taldo_fmol_h": transfer,
                "pentose_nadp_mM": nadp,
                "pentose_nadph_mM": nadph,
                "pentose_nadk_fmol_h": nadk_rate,
                "pentose_nadpase_fmol_h": nad_return,
                "pentose_nadphase_fmol_h": nadh_return,
                "pentose_external_nadph_use_fmol_h": use,
                "pentose_external_nadph_supply_fmol_h": supply,
                "pentose_carbon_residual_fmol_h": float(carbon_residual),
            })
