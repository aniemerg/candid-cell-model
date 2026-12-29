"""Q9BZB8, PMID 18752464 supports CPEB1 binding to the HIF1A
3' UTR and insulin-responsive translation in SK-N-MC cells.
Borrow the Gld2 recruitment mechanism from dendritic polyadenylation
(PMID 22727665). TENT2 identity for HIF1A is an assumption.
Use a preactivated CPEB1 pulse after release of deadenylase.
The downstream INSR response represents initiation on already
licensed templates, separate from this tail-dependent step.

Replace a portion of competent HIF1A with stored message. Resolve
the last four additions to a near-ready tail as an illustrative
block. Retain adenylates on the message through repeated translation.
Count message and factors in each complex. Compare p300 availability
and competing TENT2 use as CPEB1 varies. Assume 1 T unit encounters,
2 T CPEB1 residence and 1 T extension at unit ATP."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import move
from runs.contributions.l04_tent2 import active
from runs.contributions.l05_cpeb2 import message
from runs.contributions.l10_exchange import atp_c
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l09_turnover import Access


class TailLicensing(Component):
    source = __doc__
    cpeb: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    extension = parameter(1 / (U * T), nonnegative=True)
    capture = cycle(rate=association * cpeb * stored,
                    per_cycle=[move(1, stored, held), spend(1, cpeb)])
    leave = cycle(rate=off * held, per_cycle=[move(1, held, stored), form(1, cpeb)])
    recruit = cycle(rate=association * writer * held,
                    per_cycle=[move(1, held, loaded), spend(1, writer)])
    extend = cycle(rate=extension * loaded * atp,
                   per_cycle=[move(1, loaded, message), form(1, writer), form(1, cpeb),
                              spend(4, atp), form(4, ppi)], publish_extent=True)


cpeb = cell.stock(cytosol, "active_cytoplasmic_cpeb1", U)
stored = cell.stock(cytosol, "stored_short_tail_hif1a", U)
held = cell.stock(cytosol, "cpeb1_hif1a", U)
loaded = cell.stock(cytosol, "tent2_cpeb1_hif1a", U)
reaction = TailLicensing(
    cpeb=cpeb,
    stored=stored,
    held=held,
    loaded=loaded,
    writer=active,
    message=message,
    atp=atp_c,
    ppi=ppi,
)
parts: tuple[Component, ...] = (reaction, Access(pool=held).named("cpeb1_hif1a_access"),)
start: dict[Stock, Quantity] = {
    cpeb: 0 * U,
    stored: 0 * U,
    held: 0 * U,
    loaded: 0 * U,
}
