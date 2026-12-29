"""Reactome 99 R-HSA-9993672 and human CPX-2626 (CLXN Q9HAE3).
Resolve the previously buffered complex in l12_dnaaf19. Assume one of
each partner per registration site. Restrict to the fully occupied
cohort without inferring absolute dependence of all arms on CLXN.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_dynein2 import cilium
from runs.nuclear_inventory import cell


class OuterDockingComplex(Component):
    source = (
        "Supply delivered partners in a motile cilium. Resolve ODAD1:3 "
        "first. Lump remaining encounters without inferring binding order. "
        "Use assumed 1 T stages at unit inputs as in l12_dnaaf19. Treat "
        "complexes as stable over the assembly window. Calcium buffered."
    )
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    four: Stock = reads_amount(U)
    calaxin: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    associate = parameter(1 / (U * T), nonnegative=True)
    recruit = parameter(1 / (U * U * U * T), nonnegative=True)
    initiate = cycle(rate=associate * one * three,
                     per_cycle=[spend(1, one), spend(1, three), form(1, pair)])
    finish = cycle(rate=recruit * pair * two * four * calaxin,
                   per_cycle=[move(1, pair, complete), spend(1, two), spend(1, four), spend(1, calaxin)],
                   publish_extent=True)


one, two, three, four, calaxin, pair, docking = (
    cell.stock(cilium, name, U) for name in (
        "odad1", "odad2", "odad3", "odad4", "clxn", "odad1_odad3", "outer_arm_docking_complex",
    )
)
assembly = OuterDockingComplex(one=one, two=two, three=three, four=four,
                               calaxin=calaxin, pair=pair, complete=docking)
parts: tuple[Component, ...] = (assembly,)
# Use preassembled docking or the equivalent separate partners for the pulse.
# Count each constituent in docking and in l12_dnaaf19.used after installation.
start: dict[Stock, Quantity] = {s: 0 * U for s in (one, two, three, four, calaxin, pair, docking)}
