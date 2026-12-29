"""R-HSA-5576895, PMID 24096171 (human ventricular expression),
doi:10.1085/jgp.202213300 (faster recovery with iFGF12B coexpression).
Compare second-pulse sodium uptake and Na/K pump use at fixed total
Nav1.5 with FGF13 alone or competing intracellular FGF12B. Count one
intact channel and one factor while bound. Leave beta partners in
place and return recovered pores to the existing current pathway.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, reads_amount
from runs.contributions.l02_scn5a import inactive, surface
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_fgf13 import ChannelTail, recovery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Fgf12Reset(Component):
    source = (
        "Assume mutually exclusive tail occupancy during recovery. "
        "Borrow FGF13 assisted 1/T and repolarization gate. Resolve "
        "the direction only, omitting voltage dependence."
    )
    complexed: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    reset = cycle(rate=recovery.repolarized * recovery.assisted * complexed,
                  per_cycle=[move(1, complexed, available), form(1, factor)], publish_extent=True)


free = cell.stock(cytosol, "cardiac_fgf12b", U)
bound = cell.stock(cytosol, "inactive_nav15_fgf12b", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("fgf12b_access"),
    Access(pool=bound).named("nav15_fgf12b_access"),
    synthesis(free, 0 * U / T, source="Optional intracellular ventricular isoform."),
    degradation(free, 0.05 / T, source="Assume free lifetime 20 T, slow relative to recovery."),
    ChannelTail(scaffold=inactive, partner=free, assembled=bound).named("fgf12b_tail"),
    Fgf12Reset(complexed=bound, available=surface, factor=free),
)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
