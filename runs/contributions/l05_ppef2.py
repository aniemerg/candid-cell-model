"""O14830. PMID 20674765 reports ASK1 association and inhibition
in COS-7 and HEK293A cells. PMC9294202 assigns Thr838, so use
the effective ASK1 activation mark rather than assuming a separate
serine site. Restrict to a permissive cytosolic cohort, given the
different cell context in PMC6379467. Borrow DUSP12 2 T unit reset
and existing QARS1 allocation of free marked ASK1. Assume water
buffered and one phosphate released. Compare DUSP12 demand and
ASK2 reactivation with matched initial ASK1."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import move
from runs.contributions.l08_dusp12 import active as marked, inactive, phosphate_c


class PpefRecovery(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(0.5 / (U * T), nonnegative=True)
    recover = cycle(rate=hydrolysis * active * marked,
                    per_cycle=[move(1, marked, inactive), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_cytosolic_ppef2", U)
reaction = PpefRecovery(
    active=active,
    marked=marked,
    inactive=inactive,
    pi=phosphate_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No sustained supply in the conditional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
}
