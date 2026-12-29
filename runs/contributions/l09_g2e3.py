"""Q7L622, PMID 41094145 mammalian pericentromeric heterochromatin.
Use a conditional G2/M cohort with accessible H3K14 sites. Occupancy
precludes K14 acetylation. Treat K9 and K14 as local site marginals
without claiming that both marks reside on the same histone.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_tftc import k14_free
from runs.contributions.l07_suv39h2 import enzyme, me2, me3, sam, sah
from runs.contributions.l09_nosip import idle, loaded
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class LocalMarking(Component):
    source = (
        "Assume nuclear UBE2D3 compatibility. Borrow 1 T transfer at "
        "unit partners from l09_ube2d1 and retain the mark during this "
        "pulse. Approximate local SUV39H potentiation by an additional "
        "fraction of the basal SUV39H2 0.1/(U² T) final-step coefficient, "
        "half maximal at 1 U H3K14ub. The existing basal request remains."
    )
    ligase: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    di: Stock = reads_amount(U)
    tri: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    gain = parameter(0.1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * ligase * charged * free,
                 per_cycle=[move(1, charged, discharged), move(1, free, marked)])
    stimulate = cycle(rate=gain * writer * di * donor * marked / (marked + 1 * U),
                      per_cycle=[move(1, di, tri), move(1, donor, spent)])


active = cell.stock(nucleus, "chromatin_active_g2e3", U)
marked = cell.stock(nucleus, "h3k14_monoub", U)
parts: tuple[Component, ...] = (
    LocalMarking(ligase=active, charged=loaded, discharged=idle, free=k14_free,
                 marked=marked, writer=enzyme, di=me2, tri=me3, donor=sam, spent=sah),
    Access(pool=loaded).named("nuclear_ube2d3_charged_access"),
    synthesis(active, 0 * U / T, source="Optional G2/M pulse alongside UBE2D3 and SUV39H2."),
    degradation(active, 0.05 / T, source="Borrow 20 T SUV39H2 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U}
