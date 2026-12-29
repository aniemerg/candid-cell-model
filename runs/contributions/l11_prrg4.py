"""Supply ER ROBO1 and vary PRRG4 before a SLIT2 pulse. Follow
surface delivery and SRGAP1 partition with ROBO2. Include every
post-ER state in ROBO1 totals, loaded only in coat totals and held
only among transit states in PRRG4 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_robo1 import receptor
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RoboRetention(InhibitorBinding):
    source = (
        "Q9BZD6 PMID 28859078 PRRG4 reduces rat Robo1 surface "
        "localization with perinuclear ER/Golgi colocalization. "
        "Transfer to human ROBO1 provisionally. Model one occupied "
        "retention site in the ERGIC/early Golgi per cargo, no claim "
        "of direct physical or WW-domain binding. Borrow 1 T unit "
        "encounter and 2 T dwell with escape back to the same transit "
        "pool. Use l11_copii trafficking and 2 T surface dispatch. "
        "Omit irreversible degradation of retained receptor."
    )


er, loaded, outbound, sorting, factor, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "er_robo1", "copii_robo1", "outbound_robo1", "early_golgi_robo1",
        "available_ergic_prrg4", "prrg4_retained_robo1",
    )
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=sorting).named("robo1_export"),
    SurfaceDelivery(arrived=sorting, exposed=receptor).named("robo1_delivery"),
    RoboRetention(inhibitor=factor, partner=sorting, bound=held),
    Access(pool=sorting).named("robo1_dispatch_access"),
    Access(pool=factor).named("prrg4_access"),
    synthesis(factor, 0 * U / T, source="Optional early secretory PRRG4 supply."),
    degradation(factor, 0.05 / T, source="Assume 20 T free lifetime, ten dispatch intervals."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
