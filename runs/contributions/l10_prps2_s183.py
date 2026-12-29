"""OPM-P54646-P11908. Compare QNG1-derived pentose delivery to
PRPP and NAMPT at fixed PRPS1 and different active AMPK input.
Each PRPS2 site lost to disassembly adds one modified monomer
before turnover. Marking produces ADP, synthesis of PRPP produces AMP.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_ampk_eef2k import AMPKInput
from runs.contributions.l05_gamma1 import active, amp, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_alpha2 import active as gamma3
from runs.contributions.l10_prps2 import prps2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PrpsTwoDisassembly(AMPKInput):
    source = (
        "PMID 29074724 AMPK phosphorylation of PRPS2 S183 and "
        "hexamer dissociation. Assume this biochemical effect extends "
        "to the optional human cohort with PRKAA2 catalytic within "
        "A2B2G1, without assigning subunit preference. Borrow l06_prps1_s180 "
        "1/(U² T) per accessible site with gamma1 AMP enhancement "
        "from l05_gamma1. Unmodified sites rapidly reassort, modified "
        "sites remain inactive through this pulse."
    )


class MusclePrpsTwo(PrpsTwoDisassembly):
    source = (
        "OPM-Q9UGI9-P11908. PRKAG3 regulates A2B1G3, PRKAA2 "
        "catalyzes. Compare equal initial trimers with PRPS1 and "
        "PRPS2 supplied in a muscle pulse. Assume the same basal "
        "transfer as A2B2G1 and no direct AMP boost (PMID 26542978). "
        "Retain l10_alpha2 nucleotide protection. Do not transfer "
        "hepatocyte PRPS2 abundance to muscle."
    )


monomer = cell.stock(cytosol, "prps2_ps183_monomer", U)
parts: tuple[Component, ...] = (
    PrpsTwoDisassembly(trimer=active, kinase=prps2, marked=monomer, atp=atp_c,
                       adp=adp_c, signal=amp, boost=9, activity=1 / (U * U * T)),
    MusclePrpsTwo(trimer=gamma3, kinase=prps2, marked=monomer, atp=atp_c,
                  adp=adp_c, signal=amp, boost=0, activity=1 / (U * U * T)),
    Access(pool=prps2).named("prps2_active_access"),
    degradation(monomer, 0.05 / T, source="Assume same mean 20 T lifetime as competent sites."),
)
start: dict[Stock, Quantity] = {monomer: 0 * U}
