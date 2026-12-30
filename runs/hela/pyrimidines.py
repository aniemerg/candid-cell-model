"""Cytosolic pyrimidine salvage, de novo completion and CTP supply.

All states are fmol/cell, fluxes fmol/cell/h, concentrations mM. One
HeLa U is cytosol_pl amol of active chains. The caller owns UMP, UTP,
UDP, UDP-sugars, PRPP and the adenylates. CMPK1 and NT5C3A belong to
uridine.py and NME1/2 to guanylate.py; their realized C fluxes enter here.
RNA incorporation and decay are the same events as in the RNA owner.

ENT1/2 are reversible and share their sites between uridine and
cytidine. PMC7318791 summarizes human ENT uridine transport Km
0.2–0.4 mM in heterologous systems. We use 0.2 mM and borrow that
midpoint for cytidine. Surface fractions, transporter turnover and
the medium concentrations are scenario assumptions. The external bath
is buffered and can supply or receive the reported net flux. Other
ENT permeants compete in real cells. An assumed background occupancy
absorbs their unknown extracellular loads.

UCK1/2 phosphorylate both nucleosides (PMIDs 11306702, 27906629).
The latter finds ~39/40-fold higher Km and 22/8-fold lower Vmax for
UCK1 than UCK2. PMID 35583288 Table 1 gives UCK2 uridine Km 207.3 µM
and Vmax 3.98 µmol/mg/min. Use that Vmax with 29.3 kDa per chain
for ~1.94/s. The 0.025 mM cytidine Km is the native l10_uck2
assumption. Use ATP as donor, with other donor routes omitted.
CDA converts cytidine to uridine and ammonium (PMID 3020594,
39 µM cytidine Km). Its turnover is an assumed 1/s.

UMPS has two distinct catalytic domains. Human recombinant WT OPRT
and OMPDC have Km 2.0 and 8.6 µM and kcat 0.74 and 1.9/s,
respectively (PMC9978035). The OPRT PRPP midpoint of 0.02 mM is
assumed. Orotate input represents unmodeled CAD/DHODH chemistry and
transport of the intermediate. It is bounded by a replaceable supply,
with no implicit PRPP or ATP credit. OMP is free here, so channeling
and product inhibition are omitted. PRPP and PPi transfers are
returned to the caller.

Human CTPS1/2 are tetrameric sites with GTP activation, glutamine
amidation and CTP feedback, PMID 20739275 and PMC2962471. The
GTP activation midpoints are 1.6/8 µM. Native l10_ctps2 uses
190 µM UTP and a twofold larger CTPS1 midpoint. Use 20 µM ATP,
0.1 mM glutamine, 0.042/0.057 mM CTP feedback and an assumed
1/s per competent chain. These are effective in-cell capacities,
with assembly, phosphorylation, filaments and free Mg absorbed in
the active-chain estimate. Direct ammonia utilization is omitted.
"""

from dataclasses import dataclass
import math
from typing import ClassVar

import numpy as np


GENES = (
    ("SLC29A1", "Q99808"), ("SLC29A2", "Q14542"),
    ("UCK1", "Q9HA47"), ("UCK2", "Q9BZX2"), ("CDA", "P32320"),
    ("UMPS", "P11172"), ("CTPS1", "P17812"), ("CTPS2", "Q9NRF8"),
)
STAGES = ("uridine_fmol", "cytidine_fmol", "cmp_fmol", "cdp_fmol",
          "ctp_fmol", "orotate_fmol", "omp_fmol")
INDEX = {name: i for i, name in enumerate(STAGES)}


def sat(value, half):
    value = max(0.0, value)
    return value / (half + value)


@dataclass(frozen=True)
class PyrimidineFlux:
    dstate_h: np.ndarray
    ump_change_fmol_h: float
    utp_change_fmol_h: float
    atp_to_adp_fmol_h: float
    glutamine_fmol_h: float
    prpp_fmol_h: float
    ppi_fmol_h: float
    ammonium_fmol_h: float
    readouts: dict


@dataclass(frozen=True)
class Pyrimidines:
    stages: ClassVar[tuple[str, ...]] = STAGES
    chemistry: bool = True
    # Concentrations of externally supplied nucleosides, assumed scenario.
    # These are not the concentrations of free bases in a defined medium.
    medium_uridine_mM: float = 0.005
    medium_cytidine_mM: float = 0.0005
    ent_membrane_fraction: float = 0.1
    ent_turnover_h: float = 3600.0
    ent_background_occupancy: float = 1.0
    cda_turnover_h: float = 3600.0
    ctps_turnover_h: float = 3600.0
    orotate_input_fmol_h: float = 0.035
    orotate_exit_h: float = 0.03
    rna_recovery: float = 0.9
    initial_ctp_mM: float = 0.278
    ctp_rna_half_mM: float = 0.080

    def __post_init__(self):
        vals = (self.medium_uridine_mM, self.medium_cytidine_mM,
                self.ent_turnover_h, self.ent_background_occupancy,
                self.cda_turnover_h, self.ctps_turnover_h,
                self.orotate_input_fmol_h, self.orotate_exit_h)
        if (not all(math.isfinite(x) and x >= 0 for x in vals)
                or not 0 <= self.ent_membrane_fraction <= 1
                or not 0 <= self.rna_recovery <= 1
                or not math.isfinite(self.initial_ctp_mM) or self.initial_ctp_mM <= 0
                or not math.isfinite(self.ctp_rna_half_mM) or self.ctp_rna_half_mM <= 0):
            raise ValueError("Invalid pyrimidine parameters")

    def initial(self, cytosol_pl):
        if not math.isfinite(cytosol_pl) or cytosol_pl <= 0:
            raise ValueError("Positive cytosol volume required")
        # Small initial intermediates are assumed. CTP is the Traut
        # mammalian whole-cell mean (PMID 7877593), borrowed as cytosol.
        return cytosol_pl * np.array((0.005, 0.001, 0.010, 0.020,
                                       self.initial_ctp_mM, 0.003, 0.001))

    def availability(self, state, cytosol_pl):
        if not self.chemistry:
            return 1.0
        ctp = max(0.0, state[INDEX["ctp_fmol"]]) / cytosol_pl
        return min(1.0, sat(ctp, self.ctp_rna_half_mM)
                   / sat(self.initial_ctp_mM, self.ctp_rna_half_mM))

    def flux(self, state, *, active_u, atp_mM, gtp_mM, glutamine_mM,
             utp_mM, prpp_mM, cytosol_pl, growth_h,
             cmp_charge_fmol_h=0.0, cdp_charge_fmol_h=0.0,
             cmp_hydrolysis_fmol_h=0.0, ump_hydrolysis_fmol_h=0.0,
             rna_c_fmol_h=0.0, decay_c_fmol_h=0.0):
        """Call after the shared CMPK1 and NME calculations.

        Add ump_change and utp_change to the uridine owner. The returned
        ATP debit includes C-directed CMPK and NME transfers, which their
        owners exclude from their ATP debit. Positive PRPP is consumed
        and positive PPi is released. Glutamine consumption releases an
        equal glutamate. CDA releases ammonium.
        """
        if not self.chemistry:
            return PyrimidineFlux(np.zeros(len(STAGES)), 0., 0., 0., 0., 0., 0., 0., {})
        vol = cytosol_pl
        u, c, cmp, cdp, ctp, oro, omp = (max(0., x) / vol for x in state)
        ent1, ent2, uck1, uck2, cda, umps, ctps1, ctps2 = (
            max(0., active_u[g]) * vol / 1000. for g, _ in GENES)
        atp, gtp, gln, utp, prpp = (max(0., v) for v in
            (atp_mM, gtp_mM, glutamine_mM, utp_mM, prpp_mM))

        # Symmetric reversible ENT transport. Both directions and both
        # nucleosides share one carrier denominator for each isoform.
        # ENT1 and ENT2 use the same assumed midpoint in this reduction.
        uo, co = self.medium_uridine_mM, self.medium_cytidine_mM
        den_ent = 1. + self.ent_background_occupancy + (uo + co + u + c) / 0.2
        ent_cap = (ent1 + ent2) * self.ent_membrane_fraction * self.ent_turnover_h
        import_u = ent_cap * (uo - u) / 0.2 / den_ent
        import_c = ent_cap * (co - c) / 0.2 / den_ent

        # Shared U/C pocket. UCK1 affinities and turnover ratios are
        # relative to UCK2, from PMID 27906629. 48 kDa per assay
        # subunit convention is avoided by using reviewed chain mass.
        atp_factor = sat(atp, 0.2)  # assumed ATP half-point
        uck_u = u / 0.2073
        uck_c = c / 0.02507
        u2 = uck2 * 1.94 * 3600. * atp_factor / (1. + uck_u + uck_c)
        u1u, u1c = u / (39. * 0.2073), c / (40. * 0.02507)
        u1 = uck1 * 1.94 * 3600. * atp_factor / (1. + u1u + u1c)
        salvage_u = u2 * uck_u + u1 * u1u / 22.
        salvage_c = u2 * uck_c + u1 * u1c / 8.
        deaminate = cda * self.cda_turnover_h * sat(c, 0.039)

        # One bifunctional UMPS chain supplies each of its two sites.
        attach = umps * 0.74 * 3600. * sat(oro, 0.002) * sat(prpp, 0.020)
        decarb = umps * 1.9 * 3600. * sat(omp, 0.0086)
        oro_supply = self.orotate_input_fmol_h
        oro_exit = self.orotate_exit_h * max(0., state[INDEX["orotate_fmol"]])

        # GTP is an activator and is retained. UTP and CTP are the
        # substrate and feedback inhibitor for both isoforms.
        common = self.ctps_turnover_h * sat(atp, 0.020) * sat(gln, 0.100)
        ctps = common * (
            ctps1 * sat(utp, 0.380) * sat(gtp, 0.0016) / (1. + ctp / 0.042)
            + ctps2 * sat(utp, 0.190) * sat(gtp, 0.0080) / (1. + ctp / 0.057))
        polymerize = max(0., rna_c_fmol_h)
        recover = self.rna_recovery * max(0., decay_c_fmol_h)
        dstate = np.array((
            import_u + deaminate + ump_hydrolysis_fmol_h - salvage_u,
            import_c + cmp_hydrolysis_fmol_h - salvage_c - deaminate,
            salvage_c + recover - cmp_charge_fmol_h - cmp_hydrolysis_fmol_h,
            cmp_charge_fmol_h - cdp_charge_fmol_h,
            cdp_charge_fmol_h + ctps - polymerize,
            oro_supply - oro_exit - attach,
            attach - decarb,
        )) - growth_h * state
        return PyrimidineFlux(
            dstate, salvage_u + decarb, -ctps,
            salvage_u + salvage_c + cmp_charge_fmol_h + cdp_charge_fmol_h + ctps,
            ctps, attach, attach, deaminate, {
                "pyrimidine_uridine_import_fmol_h": import_u,
                "pyrimidine_cytidine_import_fmol_h": import_c,
                "pyrimidine_uck_u_fmol_h": salvage_u,
                "pyrimidine_uck_c_fmol_h": salvage_c,
                "pyrimidine_cda_fmol_h": deaminate,
                "pyrimidine_umps_oprt_fmol_h": attach,
                "pyrimidine_umps_odc_fmol_h": decarb,
                "pyrimidine_orotate_input_fmol_h": oro_supply,
                "pyrimidine_orotate_exit_fmol_h": oro_exit,
                "pyrimidine_ctps_fmol_h": ctps,
                "pyrimidine_rna_c_used_fmol_h": polymerize,
                "pyrimidine_rna_c_recovered_fmol_h": recover,
            "pyrimidine_balance_fmol_h": float(dstate.sum() + growth_h * state.sum()
                    + salvage_u + decarb - ump_hydrolysis_fmol_h - ctps
                    - (import_u + import_c + oro_supply - oro_exit + recover - polymerize)),
            })
