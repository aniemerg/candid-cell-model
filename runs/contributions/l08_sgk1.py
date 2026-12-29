"""O00141 RHEA:17989. Conditional epithelial SGK1 pulse.
PMID 11696533 and PMC3199524 link NEDD4L phosphorylation to
14-3-3 binding and reduced ENaC retrieval. PMC2562081 supports
beta/epsilon heterodimers in collecting duct cells. Use one shared
YWHAB binding unit with permissive epsilon availability. Represent
one SGK1-dependent mark on a preprimed major-site background.

Compare surface ENaC retrieval and ULK1 tagging at fixed SGK3 input
with or without SGK1. Include protected in both NEDD4L and YWHAB
balances. One ATP-derived phosphate per protected ligase returns
to free Pi on reset. No new ENaC loss or ligase synthesis here.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_brf1_ywhab import ywhab
from runs.contributions.l09_nedd4l import ligase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Sgk1Protection(Component):
    source = (
        "Approximate productive phosphorylation and rapid capture as "
        "one event. Borrow SGK3 unit activity at 1 U adaptor. Assume "
        "2 T mean residence as in BRF1 and rapid buffered phosphatase "
        "reset after release. Assume bound ligase unavailable to other "
        "targets as in SGK3. Allocate shared adaptor at 2/T."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=activity * kinase * free * donor * adaptor,
                 per_cycle=[move(1, free, held), spend(1, adaptor), move(1, donor, spent)],
                 publish_extent=True)
    reset = cycle(rate=release * held,
                  per_cycle=[move(1, held, free), form(1, adaptor), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "cytosolic_active_sgk1", U)
protected = cell.stock(cytosol, "sgk1_phospho_nedd4l_ywhab", U)
route = Sgk1Protection(kinase=active, free=ligase, adaptor=ywhab, held=protected,
                       donor=atp_c, spent=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (
    route,
    Access(pool=ywhab).named("ywhab_access"),
    synthesis(active, 0 * U / T, source="Optional pulse of mature active kinase."),
    degradation(active, 0.1 / T, source="Borrow SGK3 mean lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, protected: 0 * U}
