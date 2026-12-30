"""Additional Mg-dependent clients of the shared HeLa cofactor balance.

PGM2 already converts ribose phosphates in purine_entry. Its Mg-bound
chain fraction should scale that existing reaction once. GLUL adds
glutamine synthesis from the existing glutamate, ATP and ammonia
stocks. Both retain their Mg during catalysis. The parent cofactor
solver owns all bound Mg and supplies metal-competent chain amounts.

Listrom et al., PMID 9359847, purified recombinant human glutamine
synthetase. The radioactive ammonia/glutamate assay gave 15.9
µmol/min/mg, Km 3.0 mM glutamate, 2.0 mM ATP and 0.15 mM ammonia.
At 45 kDa per chain this is approximately 11.9 reactions/s per chain.
The assay ATP Km is borrowed for MgATP at cellular Mg. Human GS is a
decamer (PMC5192420). Assume a competent site per assembled chain,
with 1% assay-to-cell capacity for unresolved assembly, regulation
and environment. This factor is replaceable, not a HeLa measurement.

The GLUL active site uses multiple divalent contacts. Two effective
Mg contacts per chain are an approximation. The shared solver may use
its common 0.2 mM site Kd for both independent sites, so the competent
fraction is the square of single-site occupancy. The PGM2 one-site
proxy follows bl_cof_pgm2 and retains the existing phosphopentomutase
kinetics and substrate pools.

One intracellular ammonium pool receives glutaminase and oxidative
deamination output from the existing fuel model. An effective
bidirectional exchange with the live well ammonium pool represents
rapid ammonia movement and unresolved pH partitioning. Its 60/h
exchange and initial 0.15 mM are scenario assumptions. The caller
diverts the reported source from the old direct-to-well route and
credits the signed bath exchange once. This preserves nitrogen.
"""

from dataclasses import dataclass

import numpy as np

from .energetics import MOLECULES_PER_FMOL


GENES = (("PGM2", "Q96G03"), ("GLUL", "P15104"))
MG_SITES = ("PGM2", "GLUL")
MG_SITE_COUNTS = {"PGM2": 1., "GLUL": 2.}
# Apply these exponents to the common single-site Mg occupancy in the
# cofactor owner, before the resulting active chain reaches each client.
MG_ACTIVE_POWERS = {"PGM2": 1., "GLUL": 2.}
STAGES = ("ammonium_fmol",)


@dataclass(frozen=True)
class ClientFlux:
    dstate_h: np.ndarray
    glutamine_fmol_h: float
    atp_to_adp_fmol_h: float
    ammonium_source_fmol_h: float
    ammonium_bath_fmol_h: float  # signed into the well
    readouts: dict


@dataclass(frozen=True)
class CofactorClients:
    cytosol_pl: float
    initial_ammonium_mM: float = .15
    exchange_h: float = 60.
    glul_assay_fraction: float = .01
    stages = STAGES

    def initial(self):
        return np.array([self.initial_ammonium_mM * self.cytosol_pl])

    def flux(self, state, *, active_u, mgatp_mM, glutamate_mM,
             ammonium_source_fmol_h, bath_ammonium_mM, growth_h):
        """Use metal-competent GLUL chains, with rates in fmol/cell/h.

        The source is an existing fuel-model nitrogen release, in
        fmol/cell/h. The signed bath flux is positive for export.
        MgATP belongs to the common adenylate/metal solution.
        """
        vol = self.cytosol_pl
        ammonium = max(0., float(state[0]))
        nh4 = ammonium / vol
        glu = max(0., glutamate_mM)
        mgatp = max(0., mgatp_mM)
        enzyme_fmol = max(0., active_u["GLUL"]) * vol / 1000.
        rate = (enzyme_fmol * 11.9 * 3600. * self.glul_assay_fraction
                * glu / (3. + glu) * mgatp / (2. + mgatp)
                * nh4 / (.15 + nh4))
        source = max(0., ammonium_source_fmol_h)
        bath = max(0., bath_ammonium_mM)
        export = self.exchange_h * (ammonium - vol * bath)
        derivative = source - rate - export - growth_h * ammonium
        return ClientFlux(
            np.array([derivative]), rate, rate, source, export,
            {"cofactor_glul_fmol_h": rate, "cofactor_glul_ammonium_fmol": ammonium,
             "cofactor_glul_ammonium_mM": nh4, "cofactor_glul_bath_export_fmol_h": export,
             "cofactor_glul_nitrogen_residual_fmol_h":
                 derivative + rate + export + growth_h * ammonium - source},
        )
