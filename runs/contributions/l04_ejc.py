"""Finite reader equivalents shared across two illustrative host RNA cohorts.

R03 CPX-682 Description and roster (MAGOHB variant, inferred by paralogy,
ECO:0005546) describe stable association through EIF4A3 and carriage on
exported mRNA. P38919 GO:0003729 includes IDA for mRNA binding. Represent
the limiting MAGOHB-Y14 pair in each core, with other partners implicit.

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
from runs.contributions import translation
from runs.nuclear_inventory import cell


class ReaderAccess(Component):
    source = "Illustrative throughput limit on the common CPX-682 pool."
    available: Stock = reads_amount(U)
    ceiling = parameter(1 / T, nonnegative=True)
    allocation = share(available, capacity=ceiling * available, grant=proportional)


class JunctionReader(Component):
    source = "CPX-682 Description. Disassembly assumes PYM1 activity in excess."
    message: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    translating: Stock = reads_amount(U)
    removal = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    engage = flow(
        source=available, target=engaged, rate=loading * message * available, publish_total=True,
    )
    # R03 CPX-680 Description (physical interaction evidence for the pair)
    # describes PYM1-linked disassembly followed by translation-dependent
    # removal of MAGOHB-Y14. Transfer this ordering to the CPX-682 roster
    # as a hypothesis. Residual is a retained pair, not direct RNA binding.
    disassemble = flow(source=engaged, target=residual, rate=turnover * engaged, publish_total=True)
    # Engaged ribosomes proxy translation on the cohort, with no individual
    # message matching. Pairs can stay stranded if all translation ceases.
    # Fold import and subsequent reassembly into return for now.
    recycle = flow(
        source=residual, target=available,
        rate=removal * translating * residual, publish_total=True,
    )


free = cell.stock(ex.cytosol, "ejc_available", U)
actb_bound = cell.stock(ex.cytosol, "ejc_actb", U)
aldh2_bound = cell.stock(ex.cytosol, "ejc_aldh2", U)
actb_pair = cell.stock(ex.cytosol, "actb_magohb_y14", U)
aldh2_pair = cell.stock(ex.cytosol, "aldh2_magohb_y14", U)
actb = JunctionReader(
    message=ex.actb_mrna, available=free, engaged=actb_bound,
    residual=actb_pair, translating=translation.actb_engaged,
).named("ejc_actb")
aldh2 = JunctionReader(
    message=ex.aldh2_mrna, available=free, engaged=aldh2_bound,
    residual=aldh2_pair, translating=translation.aldh2_engaged,
).named("ejc_aldh2")
parts: tuple[Component, ...] = (ReaderAccess(available=free), actb, aldh2)
# Synthetic cohort begins entirely available.
start: dict[Stock, Quantity] = {
    free: 1 * U, actb_bound: 0 * U, aldh2_bound: 0 * U, actb_pair: 0 * U, aldh2_pair: 0 * U,
}
