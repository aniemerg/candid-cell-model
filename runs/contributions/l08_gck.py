"""Reactome R-HSA-170825. GKRP retention and export of free hepatic
glucokinase in heterologous cells (PMID 10601273). Start from a pulse
of released GCK1. Export feeds G6P to GPI and the oxidative branch.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions.l08_nup98 import resident, primed
from runs.contributions.l08_trarg1 import glucose
from runs.contributions.l10_agl import g6p
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HepaticGlucokinase(Component):
    source = (
        "PMC3294010 reviews mammalian GCK cooperativity. Approximate "
        "the glucose Hill slope by 2 and assume 1 U midpoint. Use 1/T "
        "saturated turnover, 0.5 U ATP midpoint as for PFKL, and 1 T "
        "export at full pore abundance. No concentration calibration."
    )
    released: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transit = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    export = flow(source=released, target=active, rate=transit * released * (pore + primed),
                  publish_total=True)
    _occupancy = substrate * substrate / (substrate * substrate + 1 * U * U)
    trap = cycle(rate=turnover * active * _occupancy * atp / (atp + 0.5 * U),
                 per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


released = cell.stock(nucleus, "released_hepatic_gck1", U)
active = cell.stock(cytosol, "active_hepatic_gck1", U)
route = HepaticGlucokinase(released=released, active=active, pore=resident, primed=primed,
                           substrate=glucose, product=g6p, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="No new translation during hepatic redistribution."),
    degradation(active, 0.02 / T, source="Assume 50 T active lifetime, long compared with export."),
)
start: dict[Stock, Quantity] = {released: 0 * U, active: 0 * U}
