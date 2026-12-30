"""CPX-26666 and PMID 15537540. Select the Gi-first LGN
opening route in mitosis. One GDP-bound Gi1 and GPSM2 per NuMA
chain. Resolve two such positions per preexisting NuMA dimer
docking set as a modeling choice. No nucleotide exchange in this
route. Leave preloaded sets absent when supplying individual chains.

Compare cortical versus spindle end dynein loading at fixed NuMA
and varying beta-gamma. Count one Gi1, GDP and GPSM2 per single
and two each per cortex, anchored or recruited set.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_gpr88 import alpha
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_numa1 import cortex
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalPair(Component):
    source = (
        "Group neighboring occupied sites without assuming direct "
        "GPSM2 dimerization. Assume half the unit encounter constant "
        "for identical positions and 2 T residence before NuMA binding."
    )
    single: Stock = reads_amount(U)
    sites: Stock = reads_amount(U)
    on = parameter(0.5 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    pair = cycle(rate=on * single * single, per_cycle=[spend(2, single), form(1, sites)])
    split = cycle(rate=off * sites, per_cycle=[spend(1, sites), form(2, single)])


gpsm2 = cell.stock(cytosol, "available_gpsm2", U)
single = cell.stock(cytosol, "gpsm2_gnai1_gdp", U)
parts: tuple[Component, ...] = (
    Access(pool=single).named("single_gpsm2_access"),
    Access(pool=cortex).named("cortex_gpsm2_access"),
    SkaPairing(first=alpha, second=gpsm2, pair=single).named("gnai1_gpsm2_capture"),
    CorticalPair(single=single, sites=cortex),
)
start: dict[Stock, Quantity] = {gpsm2: 0 * U, single: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=gpsm2).named("bl_l12_gpsm2_gpsm2_access"),
)
