"""Q5VT66 RHEA:61644. PMID 21029045 reports NOHA reduction
with human mARC, cytochrome b5 and its reductase. Select the
86 micromolar apparent NOHA Km. The 180 micromolar measurement
used benzamidoxime. Assume 100 micromolar NOHA per U locally,
so 0.86 U is the illustrative MTARC1 midpoint. Track accessible
molybdenum-loaded enzyme on the cytosolic outer mitochondrial face.

At fixed NOHA, CYB5B and MTARC2 vary MTARC1 and compare RARS1
charging and NADH consumption. One NOHA returns one arginine,
oxidizing two b5 molecules. l03_mtarc2 owns recharging. Buffer
protons and water. Exclude intermediate release from NOS.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, reads_amount
from runs.contributions import l03_mtarc2 as m
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Mtarc1Reduction(Component):
    source = "Borrow MTARC2 rapid second electron delivery and 1/T saturated turnover at 2 U reduced carrier."
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    arginine: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    recover = cycle(
        rate=m.route.transfer * enzyme * reduced * substrate / (0.86 * U + substrate),
        per_cycle=[move(1, substrate, arginine), move(2, reduced, oxidized)], publish_extent=True,
    )


active = cell.stock(cytosol, "omm_active_mtarc1", U)
parts: tuple[Component, ...] = (
    Mtarc1Reduction(enzyme=active, substrate=m.substrate, arginine=m.arginine,
                    reduced=m.ferrous, oxidized=m.ferric),
    Access(pool=m.substrate).named("noha_access"),
    Access(pool=m.ferrous).named("omm_reduced_cyb5b_access"),
    synthesis(active, 0 * U / T, source="Optional outer membrane delivery."),
    degradation(active, 0.05 / T, source="Borrow MTARC2 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
