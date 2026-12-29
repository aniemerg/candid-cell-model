"""R-HSA-4641253, PMID 22575959. Choose ZNRF3 and occupied
WNT3A-FZD-LRP6. Keep distinct from free LRP6 withdrawal. Compare
RSPO2 capture and USP8 recovery as UBE2D charge changes. Hold one
complete receptor and ligase per complex through transfer. Treat
one Ub as one effective RNF43-route mark on release. Detached
material remains in that shared tag counter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_rnf43 import engaged, marked
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uba1 import charged, e2
from runs.contributions.l09_znrf3 import active
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FrizzledLigaseContact(InhibitorBinding):
    source = (
        "Assume binding at 1/(U T), escape at 0.5/T as for "
        "ZNRF3-RSPO2 contacts. Exclude DVL3 during residence."
    )


class FrizzledTransfer(Component):
    source = (
        "Borrow unit 1/(U T) transfer from ZNRF3 occupancy using "
        "surrogate UBE2D. Assume release at 1/T before the shared "
        "uptake or rescue decision."
    )
    bound: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    attach = cycle(rate=transfer * donor * bound,
                   per_cycle=[move(1, donor, spent), move(1, bound, modified)], publish_extent=True)
    separate = cycle(rate=release * modified,
                     per_cycle=[move(1, modified, tagged), form(1, ligase)])


bound = cell.stock(cytosol, "znrf3_wnt3a_fzd_lrp6", U)
modified = cell.stock(cytosol, "znrf3_wnt3a_ub_fzd_lrp6", U)
parts: tuple[Component, ...] = (
    FrizzledLigaseContact(inhibitor=active, partner=engaged, bound=bound),
    FrizzledTransfer(bound=bound, donor=charged, spent=e2, modified=modified,
                      ligase=active, tagged=marked),
    Access(pool=bound).named("znrf3_fzd_lrp6_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, modified: 0 * U}
