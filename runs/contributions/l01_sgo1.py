"""Q5FBB7. CDK1-primed SGO1 protects unopposed STAG2 domains.

PMC3531828 supports human Thr346-dependent cohesin association
and PP2A-mediated sororin protection. Supply an optional preassembled
SGO1-PP2A cohort after nuclear envelope breakdown. Assume a single
such unit protects each domain against pre-opposition loss. Represent
the tension-dependent relocation idea (PMID 24939933, yeast) as
prompt disengagement on paired attachment. No separate cleavage.

Compare unsupported domains and downstream securin tagging as SGO1
varies. Include protected once in both domain and SGO1 balances.
Free primed and protected units each carry one phosphate. The two
KMN modules enter the existing paired state together.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_knl import attached
from runs.contributions.l01_stag2 import retained, paired
from runs.contributions.l06_ireb2 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CohesionProtection(Component):
    source = (
        "Assume preassembled units and implicit centromere targeting. "
        "Borrow Kid phosphorylation scale and STAG2 alignment law. "
        "At unit inputs assume 1 T acquisition and 10 T spontaneous "
        "release. Share protected units at 2/T. No SGO1 mark removal."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    exits = share(protected, capacity=limit * protected, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.1 / T, nonnegative=True)
    alignment = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * free * atp,
                 per_cycle=[move(1, free, primed), move(1, atp, adp)], publish_extent=True)
    bind = cycle(rate=capture * primed * available,
                 per_cycle=[move(1, available, protected), spend(1, primed)])
    leave = cycle(rate=release * protected,
                  per_cycle=[move(1, protected, available), form(1, primed)])
    oppose = cycle(rate=alignment * protected * sites * sites,
                   per_cycle=[move(1, protected, paired), form(1, primed), spend(2, sites)],
                   publish_extent=True)


free, primed, protected = (
    cell.stock(cytosol, name, U) for name in (
        "mitotic_sgo1_pp2a", "sgo1_pthr346_pp2a", "stag2_sgo1_pp2a_protected",
    )
)
parts: tuple[Component, ...] = (
    CohesionProtection(kinase=pair, free=free, primed=primed, available=retained,
                       protected=protected, sites=attached, paired=paired, atp=atp_c, adp=adp_c),
    # Priming here and by cyclin A2-CDK1 in l10_ccna_sgo1 both draw on unprimed units.
    Access(pool=free).named("mitotic_sgo1_pp2a_access"),
)
start: dict[Stock, Quantity] = {free: 0 * U, primed: 0 * U, protected: 0 * U}
