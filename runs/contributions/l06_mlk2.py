"""Compare primed and fully active JNK at equal total available
MAP2K and different MKK4:MKK7 mixtures. Count two ADP per newly
activated MAP2K and retain both phosphates through downstream use.
DUSP19-bound MKK7 still contributes to the activated inventory.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l11_lzk import resting as four, active as mkk4
from runs.contributions.l12_mlk3 import resting as seven, active as mkk7
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MlkPartition(Component):
    source = (
        "Q02779 RHEA:17989. PMID 9516438 reports stronger activation "
        "of recombinant MKK7 than SEK1 by MLK2. Assume twofold "
        "occupancy weight at equal amounts and common 1 U substrate "
        "and ATP scales. Use 0.5/T maximal two-site completion, matching "
        "MLK3 dilute MKK7 coefficient at unit ATP and low competition."
    )
    kinase: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    mkk4: Stock = reads_amount(U)
    mkk7: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    preference = parameter(2, nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    _weighted = preference * second
    _rate = turnover * kinase * atp / (1 * U + atp) / (1 * U + first + _weighted)
    activate_four = cycle(rate=_rate * first,
                          per_cycle=[move(1, first, mkk4), move(2, atp, adp)], publish_extent=True)
    activate_seven = cycle(rate=_rate * _weighted,
                           per_cycle=[move(1, second, mkk7), move(2, atp, adp)], publish_extent=True)


active = cell.stock(cytosol, "active_map3k10", U)
# Newly supplied MAP3K10 must acquire Mg(2+) before catalysis.
# The initial competent amount already includes its ligand. bl_cof_map3k10
# releases it on retirement using this same hazard for occupied sites.
from runs.expression_inventory import cytosol as map3k10_location
from runs.nuclear_inventory import cell as map3k10_inventory
from runs.contributions.l09_turnover import Access as map3k10_access
map3k10_unloaded = map3k10_inventory.stock(map3k10_location, "map3k10_unloaded", U)
map3k10_retirement = 0.1 / T

parts: tuple[Component, ...] = (
    MlkPartition(kinase=active, first=four, second=seven, mkk4=mkk4, mkk7=mkk7, atp=atp_c, adp=adp_c),
    synthesis(map3k10_unloaded, 0 * U / T, source="Optional activated MLK2 cohort."),
    degradation(map3k10_unloaded, map3k10_retirement, source="Match free MLK3 lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
start[map3k10_unloaded] = 0 * U
parts = (*parts,
    map3k10_access(pool=map3k10_unloaded).named("bl_map3k10_unloaded_access"),
    map3k10_access(pool=active).named("bl_map3k10_competent_access"),
)
