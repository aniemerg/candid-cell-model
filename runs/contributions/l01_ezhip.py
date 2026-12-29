"""Compare an added nuclear EZHIP cohort with the default absent pulse.

Each held complex retains its catalytic subunit, common partners and
variant-specific set. Count held1 with EZH1 and held2 with EZH2, and both
with total EZHIP. Dissociation restores the intact writer before ordinary
disassembly. Retention can therefore also limit partner exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.nuclear_inventory import cell, nucleus, bound1, bound2


class WriterOccupancy(Component):
    source = (
        "Q86X51 row 520466 IDA. doi:10.1038/s41467-019-11800-x "
        "germ-cell context and doi:10.1038/s41467-019-09981-6 in vitro "
        "PRC2 inhibition. Assume one inhibitor per assembled complex, "
        "complete suppression while occupied and equal access for EZH1 "
        "and EZH2 as an uncertain paralog extrapolation. At 1 U inhibitor "
        "take 1 T to bind and borrow 2 T residence from PRC2 disassembly."
    )
    inhibitor: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    inhibit = cycle(rate=capture * inhibitor * writer,
                    per_cycle=[spend(1, inhibitor), spend(1, writer), form(1, held)])
    restore = cycle(rate=release * held,
                    per_cycle=[spend(1, held), form(1, writer), form(1, inhibitor)])


class WriterAllocation(Component):
    source = "Borrow l05_pcl3 proportional 2/T access. That module already allocates bound1."
    available: Stock = reads_amount(U)
    capacity = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=capacity * available, grant=proportional)


free = cell.stock(nucleus, "available_ezhip", U)
held1 = cell.stock(nucleus, "ezhip_prc2_2320", U)
held2 = cell.stock(nucleus, "ezhip_prc2_2329", U)
first = WriterOccupancy(inhibitor=free, writer=bound1, held=held1).named("ezhip_ezh1")
second = WriterOccupancy(inhibitor=free, writer=bound2, held=held2).named("ezhip_ezh2")
parts: tuple[Component, ...] = (
    first, second, WriterAllocation(available=free).named("ezhip_access"),
    WriterAllocation(available=bound2).named("ezh2_prc2_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, held1: 0 * U, held2: 0 * U}
