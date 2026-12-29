"""P07307. Can H1 availability partition ASGR2 between exit and ERQC?

PMID 2919187 motivates selecting an H1 trimer with one H2 among
possible stoichiometries for efficient asialoorosomucoid uptake.
PMID 8314799 found substantial loss of unassembled human H2b in
fibroblasts. Model a failure-prone subset with competing maturation
and presentation to ERAD. Do not convert the fibroblast percentage
into a hepatic loss constant. Exclude H2a and unpartnered export.
Assume permissive palmitoylation and maturation during transit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l02_asgr import surface
from runs.contributions.l09_erad import presented
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AsialoglycoproteinAssembly(Component):
    source = (
        "Assume effective 1/(U T) assembly including late folding "
        "and 2 T competing commitment to ER quality control. PMID "
        "29449567 hepatocyte gene half-lives 36.232 and 36.693 h "
        "do not distinguish early H2b rejection from mature turnover."
    )
    trimer: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    rejected: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    selection = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=association * trimer * subunit,
                 per_cycle=[move(1, subunit, ready), spend(1, trimer)], publish_extent=True)
    reject = flow(source=subunit, target=rejected, rate=selection * subunit, publish_total=True)


trimer, h2b, ready, loaded, outbound, golgi = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_asgr1_trimer", "er_asgr2_h2b", "er_assembled_asgpr", "copii_asgpr", "outbound_asgpr", "golgi_asgpr",
))
parts: tuple[Component, ...] = (
    Access(pool=h2b).named("h2b_assembly_access"),
    AsialoglycoproteinAssembly(trimer=trimer, subunit=h2b, ready=ready, rejected=presented),
    Budding(cargo=ready, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("asgpr_export"),
    SurfaceDelivery(arrived=golgi, exposed=surface).named("asgpr_delivery"),
)
# Compare lysosomal cargo and ERAD presentation as H1 varies.
# Each newly delivered receptor contains three H1 and one H2b.
# Count cumulative rejection when closing the H2b pulse balance.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
