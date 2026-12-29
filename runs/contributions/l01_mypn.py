"""Q86TC9, PMID 11309420, PMID 12482578. Cardiac Z-line pulse.
Supply free nebulette instead of preformed l12_nebl sites. Vary
MYPN and compare bound PIP2 and proximal TPM1 installation. Count
one ACTN2 dimer, titin Zr7 contact, PIP2 and MYPN across intermediate,
new sites, captured and resident states. The latter three also
retain one nebulette. Do not add thin filament material here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l12_actn2 import anchored
from runs.contributions.l12_nebl import sites
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyopalladinBridge(Component):
    source = (
        "Assume MYPN binds titin-associated ACTN2 before capturing "
        "one nebulette SH3 site. Simultaneous occupancy is provisional. "
        "Borrow 1 T unit-stock encounter and 4 T residence from ACTN2. "
        "Assume a completed tether persists over the decoration pulse."
    )
    anchor: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.25 / T, nonnegative=True)
    bind = cycle(rate=binding * anchor * scaffold,
                 per_cycle=[move(1, anchor, intermediate), spend(1, scaffold)])
    leave = cycle(rate=off * intermediate,
                  per_cycle=[move(1, intermediate, anchor), form(1, scaffold)])
    tether = cycle(rate=binding * intermediate * partner,
                   per_cycle=[move(1, intermediate, positioned), spend(1, partner)], publish_extent=True)


scaffold = cell.stock(cytosol, "cardiac_free_mypn", U)
partner = cell.stock(cytosol, "free_nebulette", U)
held = cell.stock(cytosol, "actn2_pip2_zr7_mypn", U)
parts: tuple[Component, ...] = (
    MyopalladinBridge(anchor=anchored, scaffold=scaffold, intermediate=held, partner=partner, positioned=sites),
    Access(pool=anchored).named("mypn_anchor_access"),
    Access(pool=held).named("mypn_intermediate_access"),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, partner: 0 * U, held: 0 * U}
