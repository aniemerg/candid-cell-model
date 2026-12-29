"""Reactome R-HSA-9969515. PMC4168999 shows HEATR2 association
with DNAI2 in human bronchial epithelia. Assume DNAI2 visits the
HEATR2-containing focus in l12_dnaaf5 before productive pairing
with DNAI1. This order is illustrative, other assembly factors
permissive. Use the resulting heterodimer plus a matched light-chain
cohort as input to l12_shulin instead of preloading accessory sets.

Compare distal packaging and competing SPAG1 availability under DNAI1
limitation. Count one DNAI2 per occupied focus, one of each intermediate
chain in the pair and each subsequent arm. Occupied focus retains its
HEATR2, SPAG1 and DNAAF2 until release or handoff.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l12_dnaaf5 import focus
from runs.contributions.l12_shulin import accessory
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IntermediatePairing(Component):
    source = __doc__
    focus: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    lights: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    # Borrow 1 T unit encounter and 2 T residence from EarlyFocus.
    limit = parameter(2 / T, nonnegative=True)
    access = share(focus, capacity=limit * focus, grant=proportional)
    exits = share(held, capacity=limit * held, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * two * focus, per_cycle=[move(1, focus, held), spend(1, two)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, focus), form(1, two)])
    handoff = cycle(rate=bind * held * one, per_cycle=[move(1, held, focus), move(1, one, pair)],
                    publish_extent=True)
    complete = cycle(rate=bind * pair * lights, per_cycle=[move(1, pair, matched), spend(1, lights)],
                     publish_extent=True)


one, two, held, pair, lights = (
    cell.stock(cytosol, name, U) for name in (
        "available_dnai1", "available_dnai2", "dnaaf5_focus_dnai2", "dnai1_dnai2", "oda_light_chain_set",
    )
)
parts: tuple[Component, ...] = (
    IntermediatePairing(focus=focus, one=one, two=two, held=held, pair=pair, lights=lights, matched=accessory),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (one, two, held, pair, lights)}
