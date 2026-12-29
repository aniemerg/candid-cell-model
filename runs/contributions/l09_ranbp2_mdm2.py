"""R-HSA-5228523, PMID 12393906 supports RanBP2-mediated MDM2
sumoylation in vitro. Use l08_hnrnpc catalytic pore equivalents.
Amounts of other nucleoporins in hepatocytes do not determine the
number of competent sites. Supply only a distinct incoming MDM2
pulse at the cytoplasmic filament. Both exits join nuclear MDM2.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_hnrnpc import ranbp2
from runs.contributions.l09_arf import mdm, modified, charged, free
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class IncomingMdm(Component):
    source = (
        "Borrow pore SUMO1 transfer 1/(U² T) and assume a competing "
        "one-T passage without modification. Include rapid delivery "
        "after conjugation in the transfer event. Import machinery "
        "buffered. l09_arf alone resets the nuclear modification."
    )
    enzyme: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    pass_unmodified = cycle(rate=transit * incoming, per_cycle=[move(1, incoming, plain)])
    modify = cycle(rate=transfer * enzyme * incoming * donor,
                   per_cycle=[move(1, incoming, tagged), move(1, donor, empty)], publish_extent=True)


incoming = cell.stock(nucleus, "pore_incoming_mdm2", U)
parts: tuple[Component, ...] = (
    IncomingMdm(enzyme=ranbp2, incoming=incoming, donor=charged, empty=free,
                plain=mdm, tagged=modified),
    Access(pool=incoming).named("pore_mdm2_access"),
)
start: dict[Stock, Quantity] = {incoming: 0 * U}
