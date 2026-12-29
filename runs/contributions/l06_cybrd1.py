"""Model an apical bath with basolateral HEPH input omitted.
Compare DMT1 uptake and lysosomal reductase access as CYBRD1 varies
at fixed SVCT supply. One outside Fe per electron, two per imported
labile load. Include radical and DHA when closing vitamin totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_cp import ferric, ferrous
from runs.contributions.l09_cyb561a3 import radical
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_svct1 import inside
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ApicalReduction(Component):
    source = (
        "Q53TN4 RHEA:30403 R-HSA-917805 PMIDs 17068337 and 30272000. "
        "Use accessible extracellular ferric equivalents and cytosolic "
        "ascorbate. Borrow CYB561A3 dilute unit transfer, buffered proton "
        "and existing radical dismutation. Assume two unit donor demands "
        "per T shared with ER and lysosomal transfer."
    )
    enzyme: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * oxidized * donor,
                   per_cycle=[move(1, oxidized, reduced), move(1, donor, spent)],
                   publish_extent=True)


active = cell.stock(cytosol, "apical_holo_cybrd1", U)
parts: tuple[Component, ...] = (
    ApicalReduction(enzyme=active, oxidized=ferric, reduced=ferrous, donor=inside, spent=radical),
    Access(pool=inside).named("cytosolic_ascorbate_access"),
    synthesis(active, 0 * U / T, source="Optional active apical delivery."),
    degradation(active, 0.1 / T, source="Borrow 10 T CYB561A3 mean lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
