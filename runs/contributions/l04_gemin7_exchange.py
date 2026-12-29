"""PMID 12065586 Sm interactions and PMC2682908 U1 assembly
in cell extracts. Represent the proposed exchange on a supplied
U1 five-Sm cohort still retaining Gemin6/7. No claim that all
subcores contain these proteins. Replace the same amount of
l06_snrpb.first. One SmD3-B closes the ring as one Gemin6/7
pair becomes available to Gemin8-SMN. Compare dimer input at
matched held U1 and incomplete SMN for U2 competition and new
SMN assembly. Count held once in Gemin6, Gemin7 and RNA totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_gemin6 as gem, l06_snrpb as ring
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SubcoreExchange(Component):
    source = (
        "Assume UNRIP permissive and borrow 1 T unit-dimer closure "
        "from SmRingClosure, including subsequent nuclear entry."
    )
    held: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    particle: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    complete = cycle(rate=capture * dimer * held,
                     per_cycle=[move(1, held, particle), spend(1, dimer), form(1, released)],
                     publish_extent=True)


held = cell.stock(cytosol, "u1_subcore_gemin6_gemin7", U)
parts: tuple[Component, ...] = (
    SubcoreExchange(held=held, dimer=ring.dimer, particle=ring.free_u1, released=gem.pair),
)
start: dict[Stock, Quantity] = {held: 0 * U}
