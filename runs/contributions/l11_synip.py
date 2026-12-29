"""Conditional adipocyte STXBP4 pulse. Compare SNAP23 pairing and
GLUT4 fusion at equal free STX4 input with varying active AKT2.
Each occupied unit holds one Synip and one STX4, each marked unit
one phosphate. Retain the preassembled ready sets independently.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_vamp5 import syntaxin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_c2cd5 import akt2
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SynipRelease(Component):
    source = (
        "PMC2171785 AKT2-dependent Synip S99 phosphorylation and "
        "syntaxin-4 dissociation. PMID 15913552 disputes requirement "
        "for GLUT4 translocation in 3T3-L1 cells. Model an optional "
        "complex, allow spontaneous escape, and assume the equivalent "
        "human mark precludes rapid reassociation. Borrow SNAP23 "
        "2/(U T) binding, 1 T spontaneous stay and C2CD5 unit-input "
        "marking. Neglect turnover and reversal in the short pulse."
    )
    synip: Stock = reads_amount(U)
    target: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    association = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * synip * target, per_cycle=[move(1, synip, occupied), spend(1, target)])
    unbind = cycle(rate=escape * occupied, per_cycle=[move(1, occupied, synip), form(1, target)])
    unlock = cycle(rate=transfer * kinase * occupied * donor,
                   per_cycle=[move(1, occupied, marked), form(1, target), move(1, donor, spent)],
                   publish_extent=True)


free, occupied, marked = states = tuple(
    cell.stock(cytosol, name, U) for name in ("free_stxbp4", "stxbp4_stx4", "akt2_marked_stxbp4")
)
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("synip_escape_or_marking"),
    SynipRelease(synip=free, target=syntaxin, occupied=occupied, marked=marked,
                 kinase=akt2, donor=atp_c, spent=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
