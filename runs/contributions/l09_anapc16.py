"""Q96DE5. PMID 25490258 human APC3–APC16 structure and
APC7 assembly, PMID 27120157 APC/C architecture. Track a
finite extra cohort of incomplete sets beside l09_cdc16.rest.
Each complete set reserves one APC16 and two APC7 for docking
to an existing CDC27 dimer. These are inventory commitments.
No stable APC16–APC7 intermediate or binding order inferred.
Compare CDC27 consumption and CDC20 loading at fixed CDC26.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_cdc16 import rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Apc16Allocation(Component):
    source = (
        "Use CDC16 dimerization scale 0.5/(U T) for APC7 and "
        "one 1 T encounter at unit inputs for matching the dimer "
        "and APC16 to spare sets. No changes to ongoing synthesis. "
        "Retire together through assembled APC/C loss."
    )
    seven: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    sixteen: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    matched: Stock = reads_amount(U)
    dimerization = parameter(0.5 / (U * T), nonnegative=True)
    commitment = parameter(1 / (U * U * T), nonnegative=True)
    pair = cycle(rate=dimerization * seven * seven,
                 per_cycle=[spend(2, seven), form(1, paired)])
    allocate = cycle(rate=commitment * paired * sixteen * partial,
                     per_cycle=[move(1, partial, matched), spend(1, paired), spend(1, sixteen)],
                     publish_extent=True)


seven, paired, sixteen, partial = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "unpaired_anapc7", "available_anapc7_dimer", "available_anapc16",
        "apc_without_apc3_6_7_12_16",
    )
)
parts: tuple[Component, ...] = (
    Apc16Allocation(seven=seven, paired=paired, sixteen=sixteen, partial=partial, matched=rest),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
