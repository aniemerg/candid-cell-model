"""R-HSA-156832 and PMID 18995835. ZIPK (DAPK3) acts directly
on L13a Ser77 in the induced human myeloid context. Model a finite
active kinase pulse following upstream activation. Use only the
L13a-bearing subset of large subunits assigned to this route, in
place of an equal amount of spare 60S. Unmodified particles may
instead return directly to unpaired 60S. Neither exit recycles to
this subset. Assume equally fast routes at unit ATP and kinase,
1/T as in the subsequent release. The phosphate stays on L13a."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from cellmodel import flow, share, proportional
from runs.contributions.l05_l13a import primed
from runs.contributions.l05_processome import spare
from runs.contributions.l10_exchange import atp_c, adp_c


class RibosomalPhosphorylation(Component):
    source = __doc__
    active: Stock = reads_amount(U)
    eligible: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    spare: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(eligible, capacity=ceiling * eligible, grant=proportional)
    bypass = flow(source=eligible, target=spare, rate=escape * eligible)
    phosphorylate = cycle(rate=activity * active * eligible * atp,
                          per_cycle=[spend(1, eligible), spend(1, atp),
                                     form(1, primed), form(1, adp)],
                          publish_extent=True)


active = cell.stock(cytosol, "active_dapk3", U)
eligible = cell.stock(cytosol, "unpaired_60s_l13a_eligible", U)
reaction = RibosomalPhosphorylation(
    active=active,
    eligible=eligible,
    primed=primed,
    spare=spare,
    atp=atp_c,
    adp=adp_c,
)
parts: tuple[Component, ...] = (reaction, *(
    process for enzyme in (active,) for process in (
        synthesis(enzyme, 0 * U / T, source="No induced ZIPK supply outside the optional pulse."),
        degradation(enzyme, 0.1 / T, source="Assume slow loss with 10 T mean lifetime."),
    )
))
start: dict[Stock, Quantity] = {
    active: 0 * U,
    eligible: 0 * U,
}
