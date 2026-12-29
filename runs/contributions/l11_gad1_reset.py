"""Compare VGAT loading and shunt entry at fixed total neuronal GAD1
input with and without AKAP5 release. Count soluble and marked GAD1
plus both retirements. Each mark carries one ATP-derived phosphate,
lost with the chain on retirement or returned on dephosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l02_akap5 import mobile
from runs.contributions.l03_pkig import active as pka
from runs.contributions.l05_gad1 import gad1
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class SolubleGadSwitch(Component):
    source = (
        "PMID 15147202 purified human GAD67 PKA inhibition via T91. "
        "Use the limiting case of full inhibition while phosphorylated, "
        "retaining PLP. PMID 7896780 brain GAD supports calcineurin "
        "reactivation. Assign that family effect to the same mark and "
        "mobile PPP3CB-PPP3R1-CaM as a hypothesis, without inferring "
        "beta specificity. Borrow tau reset 1/(U T), match kinase "
        "rate at 1 U ATP, low occupancy, water and protons buffered. "
        "No transfer of liver copy number to the neuronal pool."
    )
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    mark = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    inhibit = cycle(rate=mark * active * kinase * atp,
                    per_cycle=[move(1, active, inhibited), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=release * inhibited * phosphatase,
                    per_cycle=[move(1, inhibited, active), form(1, pi)], publish_extent=True)


marked = cell.stock(cytosol, "gad1_pt91", U)
parts: tuple[Component, ...] = (
    Access(pool=gad1).named("gad1_retirement_or_marking"),
    Access(pool=marked).named("gad1_retirement_or_recovery"),
    SolubleGadSwitch(active=gad1, inhibited=marked, kinase=pka, phosphatase=mobile,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
    degradation(marked, 0.1 / T, source="Match free GAD1 lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
