"""Q96CB8 and PMID 16239144 place INTS12 in human snRNA processing.
Transfer the INTS1 association from Drosophila (PMID 23288851) as
a hypothesis for the available human backbone. Count one INTS12
per competent INTS1:2:7 set. Assume exchange after shoulder release
and treat all preloaded scaffolds as containing that complement.

Compare 0.1 and 1 U free INTS12 at matched incomplete backbones,
shoulder and INTS11 for U1 versus U2 delivery to PHAX. Count one
INTS12 per free competent backbone and all assembled, RNA-engaged
and PP2A-associated scaffolds. Closed pulse without extra nuclease.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_ints1 as core
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class IntegratorSupport(core.IntegratorScaffold):
    source = "Borrow unit-pool 1 T assembly and 10 T residence from shoulder docking."


free = cell.stock(nucleus, "available_ints12", U)
incomplete = cell.stock(nucleus, "ints1_2_7_without_ints12", U)
parts: tuple[Component, ...] = (
    Access(pool=core.backbone).named("ints12_backbone_access"),
    IntegratorSupport(backbone=incomplete, shoulder=free, scaffold=core.backbone),
)
start: dict[Stock, Quantity] = {free: 0 * U, incomplete: 0 * U}
