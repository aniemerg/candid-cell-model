"""Q8NBI5 RHEA:71531. Human equilibrative nucleobase transporter.
PMID 26455426 reports an apparent guanine uptake Km of 1.70 µM
but attributes whole-cell accumulation in part to salvage. HPRT1
is explicit here, so use a dilute linear transport approximation
without treating the apparent Km as an intrinsic carrier affinity.

Compare GMP salvage and PNP reversal after a basolateral guanine
pulse with and without ENBT1. Transport cancels from the sum of
external and cytosolic guanine. TGT and net PNP release increase
that sum while HPRT1 removes one per salvage event.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l06_queuine import guanine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Enbt1(Component):
    source = (
        "Assume equal effective volumes and no competing purine bases. "
        "Set 1/T dilute transit at unit carrier as for ENT1. Allow 4/T "
        "cytosolic access for simultaneous HPRT1 (1), PNP (2) and "
        "outward transport (1) requests at unit partners."
    )
    carrier: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    coefficient = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(4 / T, nonnegative=True)
    access = share(cyt, capacity=ceiling * cyt, grant=proportional)
    enter = flow(source=bath, target=cyt, rate=coefficient * carrier * bath, publish_total=True)
    leave = flow(source=cyt, target=bath, rate=coefficient * carrier * cyt, publish_total=True)


carrier = cell.stock(cytosol, "basolateral_enbt1", U)
outside = cell.stock(cytosol, "guanine_outside", U)
route = Enbt1(carrier=carrier, bath=outside, cyt=guanine)
parts: tuple[Component, ...] = (
    route,
    synthesis(carrier, 0 * U / T, source="Optional basolateral cohort."),
    degradation(carrier, 0.05 / T, source="Borrow ENT1 lifetime of 20 T."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U, outside: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08_enbt1_carrier_access"),
)
