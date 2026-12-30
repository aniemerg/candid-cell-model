"""O95861 GO:0004441 IEA 93206–7. PMID 10675562 purified human
enzyme Km below 1 micromolar for PAP and 0.4 micromolar for Ins(1,4)P2.
Treat the two as competing substrates with similar affinity for this
illustration, mapping both midpoints to 1 U. No absolute conversion
of cellular U to concentration. Cytosolic PAP is separate from Golgi PAP.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share,
)
from runs.contributions.l05_dtd1 import amp
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlternativeHydrolysis(Component):
    source = (
        "Assume competitive occupancy, matched maximum turnover 1/T for "
        "order-one use over 4 T. Each event releases one phosphate. "
        "Metal and water buffered, AMP joins cytosolic salvage."
    )
    active: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    other: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    hydrolyze = cycle(
        rate=turnover * active * substrate / (substrate + other + 1 * U),
        per_cycle=[move(1, substrate, product), form(1, phosphate)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_bpnt1", U)
pap = cell.stock(cytosol, "cytosolic_pap", U)
ip2 = cell.stock(cytosol, "inositol_1_4_bisphosphate", U)
ip = cell.stock(cytosol, "inositol_4_phosphate", U)
repair = AlternativeHydrolysis(active=active, substrate=pap, other=ip2, product=amp,
                               phosphate=phosphate_c).named("bpnt1_pap")
recycle = AlternativeHydrolysis(active=active, substrate=ip2, other=pap, product=ip,
                                phosphate=phosphate_c).named("bpnt1_ip2")
# Newly supplied BPNT1 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_bpnt1
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as bpnt1_location
from runs.nuclear_inventory import cell as bpnt1_inventory
from runs.contributions.l09_turnover import Access as bpnt1_access
bpnt1_unloaded = bpnt1_inventory.stock(bpnt1_location, "bpnt1_unloaded", U)
bpnt1_retirement = 0.1 / T

supply = synthesis(bpnt1_unloaded, 0.1 * U / T, source="Synthetic supply balances unit active stock.")
loss = degradation(bpnt1_unloaded, bpnt1_retirement, source="Assume 10 T lifetime, slow against turnover.")
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (repair, recycle, supply, loss,
    SharedDraw(pool=pap).named("cytosol_cytosolic_pap_shared_draw"))
# Optional cytosolic challenges. Add both to expose competition for AMP production.
start: dict[Stock, Quantity] = {active: 1 * U, pap: 0 * U, ip2: 0 * U, ip: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=active).named("bl_l12_bpnt1_active_access"),
)
start[bpnt1_unloaded] = 0 * U
parts = (*parts,
    bpnt1_access(pool=bpnt1_unloaded).named("bl_bpnt1_unloaded_access"),
)
