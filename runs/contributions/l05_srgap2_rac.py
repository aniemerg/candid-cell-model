"""O75044. PMID 21148482 supports Rac GAP activity, PMID 27373832
neuronal synaptic context. Assume KALRN-accessible free RAC1-GTP
can encounter SRGAP2 before effector loading. This competes with
FH1 capture of the same GAP and leaves loaded FMNL1 to l01_srgap2.
Borrow 1/(U T) encounter, 0.5/T release and 1/T catalytic scales
from that branch. Bound RAC1 retains GTP until hydrolysis returns
one phosphate and one RAC1-GDP for KALRN. Water buffered."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.contributions.l01_srgap2 import gap, RacGapDock, Access
from runs.contributions.l12_kalrn import inactive, rac, phosphate_c


class NeuronalRacReset(Component):
    source = __doc__
    held: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(rate=turnover * held,
                      per_cycle=[spend(1, held), form(1, gap), form(1, inactive), form(1, pi)],
                      publish_extent=True)


held = cell.stock(cytosol, "srgap2_rac1_gtp", U)
reaction = NeuronalRacReset(
    held=held,
    gap=gap,
    inactive=inactive,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, 
    RacGapDock(receptor=gap, sites=rac, occupied=held).named("srgap2_free_rac1"),
    Access(pool=held).named("srgap2_free_rac1_access"),
)
start: dict[Stock, Quantity] = {
    held: 0 * U,
}
