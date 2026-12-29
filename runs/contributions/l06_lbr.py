"""Human-GEM 2.2.0 MAR01484 (CC BY 4.0), Q14739 RHEA:18563.
Compare SREBF2 sensitivity of TM7SF2 flux with and without a
constitutive LBR cohort. One C29 sterol per state, one NADPH
per reduction. Keep this triene separate from dihydro-FF-MAS.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_tm7sf2 import diene, triene, nadph, nadp
from runs.contributions.l06_dhcr24 import EarlyReduction
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class EnvelopeReduction(EarlyReduction):
    source = (
        "PMID 16784888 shows activity of human LBR in expression "
        "assays and no matching LBR induction during TM7SF2 induction. "
        "Assume accessible sterols equilibrate along continuous ER and "
        "nuclear envelope membranes and pyridine nucleotides through "
        "pores. Use the TM7SF2 dilute 1/(U² T) scale with buffered "
        "protons. Contribution in a given tissue remains uncertain."
    )


active = cell.stock(nucleus, "inner_membrane_active_lbr", U)
route = EnvelopeReduction(enzyme=active, substrate=triene, product=diene, donor=nadph, spent=nadp)
parts: tuple[Component, ...] = (
    route, Access(pool=triene).named("ff_mas_access"),
    # MeCP2 capture (l04_mecp2_lbr) and loss both draw free LBR.
    Access(pool=active).named("inner_membrane_lbr_access"),
    synthesis(active, 0 * U / T, source="Optional signal-independent LBR cohort."),
    degradation(active, 0.05 / T, source="Borrow illustrative DHCR24 residence of 20 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
