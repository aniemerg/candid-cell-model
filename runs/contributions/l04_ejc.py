"""Finite reader equivalents shared across two illustrative host RNA cohorts.

R03 CPX-682 Description and roster (MAGOHB variant, inferred by paralogy,
ECO:0005546) describe stable association through EIF4A3 and carriage on
exported mRNA. P38919 GO:0003729 includes IDA for mRNA binding. Represent
preassembled cores, with partners and nucleotide state implicit.

Use current cytosolic message amounts as proxies for engagement demand.
This pools deposition, export and repeated supply into a signal, without
simulating cytosolic deposition or counting sites on individual messages.
Reader commitment can outlast the signal. All rates, the shared capacity
and equal weights for these genes are hypothetical.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share,
)
from runs import expression_inventory as ex
from runs.nuclear_inventory import cell


class ReaderAccess(Component):
    source = "Illustrative throughput limit on the common CPX-682 pool."
    available: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(available, capacity=ceiling * available, grant=proportional)


class JunctionReader(Component):
    source = "CPX-682 Description. Lump release and return to service into one step."
    message: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    engage = flow(
        source=available, target=engaged, rate=loading * message * available, publish_total=True,
    )
    recycle = flow(source=engaged, target=available, rate=turnover * engaged, publish_total=True)


free = cell.stock(ex.cytosol, "ejc_available", U)
actb_bound = cell.stock(ex.cytosol, "ejc_actb", U)
aldh2_bound = cell.stock(ex.cytosol, "ejc_aldh2", U)
actb = JunctionReader(message=ex.actb_mrna, available=free, engaged=actb_bound).named("ejc_actb")
aldh2 = JunctionReader(message=ex.aldh2_mrna, available=free, engaged=aldh2_bound).named("ejc_aldh2")
parts: tuple[Component, ...] = (ReaderAccess(available=free), actb, aldh2)
# Synthetic cohort begins entirely available.
start: dict[Stock, Quantity] = {free: 1 * U, actb_bound: 0 * U, aldh2_bound: 0 * U}
