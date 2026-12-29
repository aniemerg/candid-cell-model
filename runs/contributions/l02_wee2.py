"""Optional oocyte-specific nuclear context.

P0C1S8 150805 (IEA) and 150818 (ISS). Mouse oocyte localization
work PMC2812522 supports a nuclear Wee1B route. Extrapolate one
inhibitory Tyr15 event per initially competent cyclin-CDK1 complex.
Follow one pass without CDC25 return, other inhibitory sites, cyclin
renewal or any inference of a cell-cycle transition. Use rapid nuclear
ATP exchange as in l07_npbaf.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis, degradation


class NuclearWeeTwo(Component):
    source = (
        "RHEA:10596. One ATP to ADP per modified kinase, assuming "
        "unsaturated substrates and 1/T at unit WEE2 and ATP."
    )
    enzyme: Stock = reads_amount(U)
    competent: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(rate=activity * enzyme * competent * donor,
                   per_cycle=[move(1, competent, inhibited), move(1, donor, spent)], publish_extent=True)


enzyme = cell.stock(nucleus, "active_wee2", U)
competent = cell.stock(nucleus, "oocyte_cyclin_b_cdk1", U)
inhibited = cell.stock(nucleus, "oocyte_cyclin_b_cdk1_py15", U)
route = NuclearWeeTwo(enzyme=enzyme, competent=competent, inhibited=inhibited, donor=atp_c, spent=adp_c)
supply = synthesis(enzyme, 0 * U / T, source="No continuing delivery during the optional pulse.")
loss = degradation(enzyme, 0.1 / T, source="Assume mean nuclear activity lifetime 10 T.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 0 * U, competent: 0 * U, inhibited: 0 * U}
