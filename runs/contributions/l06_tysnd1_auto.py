"""Count TYSND1 in free and occupied enzyme, fragment pairs and cleared
chain equivalents. Higher precursor occupancy protects free enzyme
from self-cleavage in this approximation and shifts local ATP use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_lonp2 import active as lon, atp, adp
from runs.contributions.l05_catalase import peroxisome
from runs.contributions.l06_tysnd1 import active
from runs.nuclear_inventory import cell


class SelfProcessing(Component):
    source = (
        "Reactome R-HSA-9033520, PMID 22002062 mammalian peroxisomal "
        "TYSND1 self-cleavage and Lon-dependent fragment turnover. "
        "Assume trans encounters between free chains, one retained and "
        "one inactivated, tuned to balance supply at 1 U free. Count "
        "both fragments as one client equivalent. Borrow l02_lonp2 "
        "unit activity and one effective ATP charge with buffered Pi."
    )
    enzyme: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    fuel: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    cleared: Stock = reads_amount(U)
    encounter = parameter(0.05 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    cut = cycle(rate=encounter * enzyme * enzyme, per_cycle=[move(1, enzyme, pair)],
                publish_extent=True)
    digest = cycle(rate=turnover * protease * pair * fuel,
                   per_cycle=[move(1, pair, cleared), move(1, fuel, spent)])


pair, cleared = (cell.stock(peroxisome, name, U) for name in (
    "tysnd1_fragment_pairs", "digested_tysnd1_equivalents",
))
parts: tuple[Component, ...] = (
    SelfProcessing(enzyme=active, pair=pair, protease=lon, fuel=atp, spent=adp, cleared=cleared).named("tysnd1_auto_selfprocessing"),
)
start: dict[Stock, Quantity] = {pair: 0 * U, cleared: 0 * U}
