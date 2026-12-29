"""PMC1316958 and Mol Endocrinol 20 (2006) 483. Ligand-dependent
TR recruitment of TRAP220/MED1 supports initiation. For the existing
positive TRE scenario model a CBP-to-Mediator exchange, assuming
MED1 present in competent free core. Recruitment order varies between
promoters. Treat exchange and subsequent scaffold delivery as a
possible contribution to pooled PIC loading, with no extra Pol II flow.

Compare matched empty scaffolds and kinase module with and without
T3:THRB input for free CBP and docked Mediator. Count one receptor,
T3 and SUMO1 per engaged TRE, plus one core per exchanged state.
Either escape or docking restores SUMO1-THRB without removing SUMO.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_mediator_pic as pic, l10_thrb as receptor
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class MediatorExchange(Component):
    source = "Borrow unit 1 T encounter and 2 T residence from CBP binding and PIC docking 2/(U T)."
    occupied: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    cbp: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(2 / (U * T), nonnegative=True)
    exchange = cycle(rate=association * occupied * core,
                     per_cycle=[move(1, occupied, held), spend(1, core), form(1, cbp)])
    escape = cycle(rate=release * held,
                   per_cycle=[move(1, held, marked), form(1, core)])
    dock = cycle(rate=transfer * held * scaffold,
                 per_cycle=[move(1, held, marked), move(1, scaffold, docked)], publish_extent=True)


held = cell.stock(nucleus, "positive_tre_thrb_med1_core", U)
parts: tuple[Component, ...] = (
    Access(pool=receptor.active).named("thrb_cbp_exchange_access"),
    Access(pool=pic.scaffold).named("pic_scaffold_access"),
    Access(pool=held).named("thrb_med1_access"),
    MediatorExchange(occupied=receptor.active, marked=receptor.marked, cbp=receptor.crebbp,
                     core=pic.med.core, held=held, scaffold=pic.scaffold, docked=pic.docked),
)
start: dict[Stock, Quantity] = {held: 0 * U}
