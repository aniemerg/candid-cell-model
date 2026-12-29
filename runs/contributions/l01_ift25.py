"""IFT25 Q9Y547. Mouse cilia PMID 22595669 and mammalian ARL6
binding PMID 25443296. Compare GPR161 export at equal IFT27 input
with varying IFT25. Each subunit counts once in cytosolic pair,
ciliary carrier and ARL6-bound carrier. Only unpaired IFT27 turns
over appreciably in this short pulse. No generic ciliogenesis gate.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l01_ift27 import carrier
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Ift25Delivery(Component):
    source = (
        "Assume stable 1:1 pairing before entry. Lump boarding IFT-B, "
        "transit and dissociation from train into 1 T net delivery, "
        "matching the unit assembly interval. Trains permissive."
    )
    small: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    join = cycle(rate=binding * small * partner,
                 per_cycle=[move(1, small, pair), spend(1, partner)])
    enter = flow(source=pair, target=arrived, rate=transit * pair, publish_total=True)


small = cell.stock(cytosol, "available_ift25", U)
partner = cell.stock(cytosol, "available_ift27", U)
pair = cell.stock(cytosol, "ift25_ift27_for_entry", U)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    Ift25Delivery(small=small, partner=partner, pair=pair, arrived=carrier),
    synthesis(partner, 0 * U / T, source="Optional mature IFT27 supply."),
    degradation(partner, 0.25 / T, source="Assume free lifetime of four transit intervals."),
    SharedDraw(pool=partner).named("cytosol_available_ift27_shared_draw"),
)
start: dict[Stock, Quantity] = {small: 0 * U, partner: 0 * U, pair: 0 * U}
