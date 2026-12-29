"""MAR08341 RHEA:25231. Compare thioredoxin recovery at fixed
NADPH and glucose with optional accessible L-arabinose. One C5
sugar becomes one C5 polyol. Preserve L-arabitol separately from
xylitol. No rate assigned to uptake or further polyol conversion.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, reads_amount
from runs.contributions.l02_akr1b1 import enzyme, glucose, reaction, nadph, nadp
from runs.contributions.l06_xylose import parts as pentose
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArabinoseReduction(Component):
    source = (
        "Human-GEM P15121. Use human muscle xylose relative affinity "
        "as a pentose proxy (PMID 2492526, l06_xylose), not a measured "
        "arabinose Km. Borrow glucose 1/(U T) low NADPH slope. Give "
        "glucose priority and assume negligible other aldoses. Buffer H+."
    )
    sites: Stock = reads_amount(U)
    hexose: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    _available = sites * reaction.half / (reaction.half + hexose)
    reduction = cycle(rate=reaction.efficiency * _available * donor * sugar / (pentose[0].half + sugar),
                      per_cycle=[move(1, sugar, alcohol), move(1, donor, spent)], publish_extent=True)


sugar = cell.stock(cytosol, "l_arabinose", U)
alcohol = cell.stock(cytosol, "l_arabitol", U)
parts: tuple[Component, ...] = (
    ArabinoseReduction(sites=enzyme, hexose=glucose, sugar=sugar, alcohol=alcohol,
                       donor=nadph, spent=nadp),
)
start: dict[Stock, Quantity] = {sugar: 0 * U, alcohol: 0 * U}
