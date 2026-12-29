"""At fixed waiting cohort vary existing IARS1 and compare competing
Trp capture. Each productive encounter returns one tRNA-Ile to charging,
one GDP factor to exchange and one ribosome to the eEF2 stage. Earlier
ternary binding and reversible loss stay with l06_iars1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_iars1 import bound, free
from runs.contributions.l06_eef1b import inactive
from runs.contributions.l06_queuine import ready
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IleDelivery(Component):
    source = (
        "P41252 RHEA:11060 and PMID 8052601 support cytosolic charging. "
        "Use that charged product after eEF1A1-GTP capture (R-HSA-156908). "
        "Assume one cognate Ile demand, GTP hydrolysis and immediate "
        "carrier release as in l05_his_delivery. Borrow 1/T delivery at "
        "0.5 U partner and 3/T mobilization including ternary dissociation. "
        "No inference about amino acid selection or error rates."
    )
    ternary: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    translocating: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(ternary, capacity=ceiling * ternary, grant=proportional)
    delivery = parameter(2 / (U * T), nonnegative=True)
    advance = cycle(rate=delivery * ternary * waiting,
                    per_cycle=[move(1, waiting, translocating), move(1, ternary, empty),
                               form(1, spent), form(1, phosphate)], publish_extent=True)


waiting = cell.stock(cytosol, "isoleucine_waiting_80s", U)
reaction = IleDelivery(ternary=bound, waiting=waiting, translocating=ready,
                       empty=free, spent=inactive, phosphate=phosphate_c)
parts: tuple[Component, ...] = (reaction,)
start: dict[Stock, Quantity] = {waiting: 0 * U}
