"""PMID 23142982. Human KSRP recognizes the pre-let-7 terminal loop
and promotes processing. Assume a susceptible fraction of the pooled
precursors. Resolve a concerted encounter with Dicer in competition
with basal capture and LIN28A. Retain KHSRP through cleavage as an
illustrative dwell. Compare an ARE template pulse at matched precursor
for duplex loading. Count assisted with Dicer, KHSRP and hairpin.
One discarded loop accompanies each released duplex.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_ksrp as are, l04_dicer as dicer
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AssistedDicing(Component):
    source = (
        "Assume effective association matching basal at 1 U KHSRP, "
        "including eligibility. Borrow 1 T cleavage dwell and buffered water."
    )
    enzyme: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    hairpin: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    duplex: Stock = reads_amount(U)
    loop: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    assist = cycle(rate=binding * enzyme * factor * hairpin,
                   per_cycle=[move(1, hairpin, occupied), spend(1, enzyme), spend(1, factor)])
    process = cycle(rate=dicer.processing.cleavage * occupied,
                    per_cycle=[move(1, occupied, duplex), form(1, loop), form(1, enzyme), form(1, factor)],
                    publish_extent=True)


occupied = cell.stock(cytosol, "khsrp_prelet7_dicer", U)
parts: tuple[Component, ...] = (
    AssistedDicing(enzyme=dicer.active, factor=are.factor, hairpin=dicer.precursor,
                   occupied=occupied, duplex=dicer.duplex, loop=dicer.loop),
)
start: dict[Stock, Quantity] = {occupied: 0 * U}
