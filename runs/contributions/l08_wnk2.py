"""Q9Y3S1. PMID 21733846 supports WNK2 association with SPAK
in mammalian brain and increased NKCC1 activity in oocytes.
PMC3242505 motivates the WNK-family activation route. Hypothesis:
WNK2 transfers one effective phosphate upon SPAK release. No
site assignment from the generic serine reaction. Exclude parallel
OSR1 and KCC2 effects to isolate NKCC1 activation.

At fixed resting SPAK vary WNK2 and compare WNK3 priming, NKCC1
delivery into the active pool and chloride available to KCC2.
Count one of each kinase in the intermediate. Each productive release
retains WNK2 and yields one phospho-SPAK plus one ADP. Further NKCC1
phosphate transfers and kinase retirement remain in l08_wnk3.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_wnk3 import idle, kinase, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WnkTwo(Component):
    source = (
        "Assume a 1:1 encounter over 1 T at unit partners. Productive "
        "release follows the WNK3 unit ATP scale. Assume an equal "
        "chance of dissociation at unit ATP, buffered Mg and protons "
        "and 2/T free enzyme access including retirement."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    recruit = cycle(rate=association * enzyme * substrate,
                    per_cycle=[spend(1, enzyme), move(1, substrate, bound)])
    separate = cycle(rate=release * bound, per_cycle=[form(1, enzyme), move(1, bound, substrate)])
    prime = cycle(rate=transfer * bound * donor,
                  per_cycle=[form(1, enzyme), move(1, bound, product), move(1, donor, spent)],
                  publish_extent=True)


active = cell.stock(cytosol, "active_wnk2", U)
bound = cell.stock(cytosol, "wnk2_spak", U)
route = WnkTwo(enzyme=active, substrate=idle, bound=bound, product=kinase, donor=atp_c, spent=adp_c)
# Newly supplied WNK2 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_wnk2
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as wnk2_location
from runs.nuclear_inventory import cell as wnk2_inventory
from runs.contributions.l09_turnover import Access as wnk2_access
wnk2_unloaded = wnk2_inventory.stock(wnk2_location, "wnk2_unloaded", U)
wnk2_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    route, Access(pool=active).named("wnk2_access"),
    synthesis(wnk2_unloaded, 0 * U / T, source="Optional competent neuronal WNK2."),
    degradation(wnk2_unloaded, wnk2_retirement, source="Assume 10 T free lifetime as for SPAK."),
)
start: dict[Stock, Quantity] = {active: 0 * U, bound: 0 * U}
start[wnk2_unloaded] = 0 * U
parts = (*parts,
    wnk2_access(pool=wnk2_unloaded).named("bl_wnk2_unloaded_access"),
)
