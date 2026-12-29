"""Resolve trans recruitment upstream of the nectin-3 afadin choice.

Q9NQS3, PMID 11544254 supports opposed nectin-1 and nectin-3 at
puncta adherentia. In this scenario each pre-existing l01_afadin
tail state denotes one trans pair at a contact, including both
afadin complexes and the actin tether. Supply free sites instead of
preformed contacts to compare F-actin retention at fixed afadin and
varied opposed nectin-1. Count each pair once for each nectin.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_afadin import route, tail
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NectinContact(Component):
    source = (
        "Model one apposed extracellular binding site per surface "
        "nectin-3, using the cytosolic interface index. Assume rapid "
        "afadin access after trans capture and release before separation "
        "as an ordered limiting case. Borrow afadin unit encounter and "
        "2 T tether residence. No independent opposing cell dynamics."
    )
    surface: Stock = reads_amount(U)
    opposed: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=route.binding * surface * opposed,
                    per_cycle=[move(1, surface, pair), spend(1, opposed)], publish_extent=True)
    release = cycle(rate=off * pair, per_cycle=[move(1, pair, surface), form(1, opposed)])


surface = cell.stock(cytosol, "unpaired_surface_nectin3", U)
opposed = cell.stock(cytosol, "opposed_nectin1", U)
parts: tuple[Component, ...] = (NectinContact(surface=surface, opposed=opposed, pair=tail),)
start: dict[Stock, Quantity] = {surface: 0 * U, opposed: 0 * U}
