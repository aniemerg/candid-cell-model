"""MOCS1 supplies cPMP. MOCS3 remains the sole owner of carrier
adenylation and sulfur loading. Each MPT delivered to gephyrin costs
two loaded MOCS2A, returning both for recharge in competition with URM1.
Count the trapped intermediate as one pterin, one sulfur and one
MOCS2B dimer. No additional ATP charge for either sulfur transfer.
"""
from cellmodel import Component, Quantity, Stock, U, T, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l01_gphn import mpt
from runs.contributions.l05_mocs3 import mocs, mocs_s
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_mocs1 import cpmp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class PterinSulfurTransfer(Component):
    source = (
        "PMC9607355 Fig 1 human MoCo pathway, RHEA:43616 upstream. "
        "Pool mitochondrial exit at 1/T without assigning transporter "
        "or energy coupling. Model one occupied site per MOCS2B dimer "
        "with sequential carrier exchange. Assume rapid carrier docking, "
        "unit-input transfer hazards 1/T as in MOCS1. Only the second "
        "step releases MPT. Water and proton balance buffered."
    )
    matrix: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    export_rate = parameter(1 / T, nonnegative=True)
    first = parameter(1 / (U * U * T), nonnegative=True)
    second = parameter(1 / (U * T), nonnegative=True)
    export = flow(source=matrix, target=substrate, rate=export_rate * matrix, publish_total=True)
    open_ring = cycle(rate=first * dimer * substrate * loaded,
                      per_cycle=[move(1, substrate, intermediate), spend(1, dimer), move(1, loaded, empty)],
                      publish_extent=True)
    finish = cycle(rate=second * intermediate * loaded,
                   per_cycle=[move(1, intermediate, product), form(1, dimer), move(1, loaded, empty)],
                   publish_extent=True)


substrate = cell.stock(cytosol, "cpmp", U)
dimer = cell.stock(cytosol, "active_mocs2b_dimer", U)
intermediate = cell.stock(cytosol, "mocs2b_monothiolated_pterin", U)
parts: tuple[Component, ...] = (
    Access(pool=dimer).named("mocs2b_access"),
    Access(pool=mocs_s).named("mocs2a_sulfur_access"),
    PterinSulfurTransfer(matrix=cpmp, substrate=substrate, dimer=dimer, loaded=mocs_s,
                         empty=mocs, intermediate=intermediate, product=mpt),
    synthesis(dimer, 0.025 * U / T, source="Assume one idle dimer per two initial carrier units."),
    degradation(dimer, 0.05 / T, source="Borrow gephyrin free lifetime. Occupied dimer protected."),
)
start: dict[Stock, Quantity] = {substrate: 0 * U, dimer: 0.5 * U, intermediate: 0 * U}
