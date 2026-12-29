"""Q99102. Does early MUC4 association redirect nascent ERBB2?

PMC1483030 and PMID 12748185 support early complex formation
and apical redistribution in polarized epithelia. Select a human
analog with membrane MUC4 beta retained in its mucin unit. Follow
one nascent pair before export, never converting a surface HER2
tail back into nascent protein. Assume permissive processing and
one effective COPII slot per cargo or pair. Keep apical complexes
apart from basolateral HER3 and leave their signaling unresolved.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l12_ptpn18 import free as basolateral
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyMucinPair(Component):
    source = (
        "Assume stable association over transit at a 1 T unit "
        "encounter, competitive with direct COPII loading. Only "
        "unpaired HER2 enters the kinase-ready basolateral cohort."
    )
    mucin: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    encounter = parameter(1 / (U * T), nonnegative=True)
    associate = cycle(rate=encounter * mucin * receptor,
                      per_cycle=[move(1, receptor, pair), spend(1, mucin)], publish_extent=True)


mucin, receptor, pair, apical, coapical = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_muc4", "er_new_erbb2", "er_muc4_erbb2", "apical_muc4", "apical_muc4_erbb2",
))
parts: tuple[Component, ...] = (
    Access(pool=mucin).named("er_muc4_access"),
    Access(pool=receptor).named("er_erbb2_access"),
    EarlyMucinPair(mucin=mucin, receptor=receptor, pair=pair),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
for name, cargo, target in (
    ("muc4", mucin, apical), ("erbb2", receptor, basolateral), ("muc4_erbb2", pair, coapical),
):
    loaded, outbound, golgi = stages = tuple(cell.stock(cytosol, prefix + name, U)
                                            for prefix in ("copii_", "outbound_", "golgi_"))
    parts += (
        Budding(cargo=cargo, capacity=free, loaded=loaded, outbound=outbound,
                arrived=golgi).named(name + "_er_exit"),
        SurfaceDelivery(arrived=golgi, exposed=target).named(name + "_delivery"),
    )
    start.update({s: 0 * U for s in stages})
# Compare HER3 phosphorylation at fixed new receptor and heregulin
# while varying ER mucin. Every paired stage counts one of each chain
# and every loaded stage consumes one coat slot.
