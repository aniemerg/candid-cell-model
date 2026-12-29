"""R-HSA-1855176, IPPK phosphorylates Ins(1,3,4,5,6)P5 to IP6 in the
nucleus. This cell has two IP5 pools. The one NUDT3 makes is already
taken to IP6 by the cytosolic IPPK of l03_ippk. The other, the
Ins(1,3,4,5,6)P5 that ITPK1 (l10_itpk1, l10_itpk1_branch), nuclear IPMK
(l10_ipmk) and the IPMK route of l10_ipmk_five all fill, had no kinase
at all: everything made it and nothing consumed it. This is the step
Reactome places in the nucleus, and it closes that end.

Enzyme and molecular form: nuclear IPPK, the IP5 2-kinase, acting on
Ins(1,3,4,5,6)P5 with ATP. What distinguishes the changed form
downstream: IP5 sits at the end of the branch, while IP6 is the
substrate of the shared IP6/5-IP7 cycle, so what is made here reaches
IP6K2 pyrophosphorylation (l12_ip6k2), the NUDT4 return (l10_nudt4) and
the nuclear bisdiphosphoinositol route (l10_nuclear_ppip4), and is what
makes IP5 supply felt there at all.

Compartments: the nuclear kinase is counted separately from the
cytosolic one, so the two enzyme pools can differ, while the substrate
and product keep the cytosol-indexed stocks their own modules use with
rapid pore exchange assumed, as l10_ipmk states for IP5 and ATP.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l03_ippk import InositolPentakisphosphateKinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_itpk1 import five
from runs.contributions.l10_nudt4 import ip6
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class NuclearIp5Kinase(InositolPentakisphosphateKinase):
    source = (
        "R-HSA-1855176 with PMID 12084730, the same study l03_ippk "
        "cites for the human enzyme, and PMID 17705785 and 17702752 "
        "for its nuclear localisation, as recalled and not re-read "
        "here. Borrowed unchanged from that module: the UniProt "
        "Q9H8X2 Km of 0.43 micromolar at 1 micromolar per U, the "
        "saturated 1/T turnover at unit ATP, buffered magnesium and a "
        "linear ATP response. Assumed: the whole ITPK1-route IP5 pool "
        "is an eligible isomer, since that route is written as "
        "Ins(1,3,4,5,6)P5, so no accessible fraction below one is "
        "applied, unlike the mixed NUDT3 input there."
    )


# Owned here: the nuclear IPPK pool. Ins(1,3,4,5,6)P5 keeps its owner
# (l10_itpk1), IP6 keeps l10_nudt4, and ATP and ADP keep l10_exchange.
active = cell.stock(nucleus, "nuclear_active_ippk", U)
parts: tuple[Component, ...] = (
    NuclearIp5Kinase(enzyme=active, substrate=five, product=ip6, atp=atp_c,
                     adp=adp_c).named("l06_ippk_nuclear_conversion"),
    Access(pool=active).named("l06_nuclear_ippk_access"),
    synthesis(active, 0.1 * U / T, source="Borrow the cytosolic IPPK supply, balanced at 1 U."),
    degradation(active, 0.1 / T, source="Borrow the same illustrative 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 1 * U}
