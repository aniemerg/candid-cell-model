"""Supply SEC13 and incomplete edge sets. Compare COPII cargo
loading and Y-complex access at variable ER ULK1. Treat one SEC23A
as limiting per edge set. Count that chain in intact and completed
sets or free and marked forms. Each split leaves a SEC31A dimer
with remaining partners. No new coat supplied by the marking cycle.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l08_sec13 import edge
from runs.contributions.l09_pi3p import surface
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EdgeRegulation(Component):
    source = (
        "OmniPath O75385-Q15436 PMID 28486929 ULK1 phosphorylation "
        "reduces SEC23A interaction with SEC31A. Use the ER-localized "
        "ULK1 complex as accessible kinase. Assume one effective mark "
        "and rapid separation before SEC13 completion, with negligible "
        "residual interaction. Assume 1 T unit kinase and reassociation "
        "times, 2 T phosphatase delay and 2/T access as in ER targeting. "
        "PMIDs 35579278 and 29449567 hepatocyte SEC23A 580000 copies "
        "and 116.429/128.658 h do not calibrate edge U or T. Retain "
        "the short stable scaffold pulse of l08_sec13."
    )
    kinase: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(assembled, capacity=limit * assembled, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    separate = cycle(rate=activity * kinase * assembled * atp,
                     per_cycle=[move(1, assembled, marked), form(1, partners), move(1, atp, adp)],
                     publish_extent=True)
    erase = cycle(rate=reset * marked, per_cycle=[move(1, marked, free), form(1, pi)])
    bind = cycle(rate=association * free * partners,
                 per_cycle=[move(1, free, assembled), spend(1, partners)])


marked = cell.stock(cytosol, "ulk1_phospho_sec23a", U)
free = cell.stock(cytosol, "available_sec23a", U)
partners = cell.stock(cytosol, "sec31a_coat_set_without_sec23a", U)
parts: tuple[Component, ...] = (
    EdgeRegulation(kinase=surface, assembled=edge, marked=marked, free=free,
                   partners=partners, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {marked: 0 * U, free: 0 * U, partners: 0 * U}
