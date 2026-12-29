"""P29972 RHEA:29667. Plasma membrane AQP1 water pathway.
PMID 1373524, human CHIP28 in oocytes, supports osmotic water flux.
Count active water pores in assembled tetramers, four per tetramer.
Omit the separate cGMP-gated central cation mode (PMID 14561230).

Compare LRRC8A:D response and KCC4 exchange after identical ionic
imbalances with and without one U surface AQP1. At fixed 14 U
osmoles adding one U to one U AQP8 halves the ideal relaxation time
without changing equilibrium. Inside + outside water stays fixed.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l12_aqp8 as water
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class WaterAccess(Component):
    source = (
        "Assume 4/T water access per side. With 14 U total osmoles "
        "and up to 2 U active pores the maximum individual departure "
        "hazard is 2/T so neither direction is capped. Outside this "
        "range independent caps can distort the osmotic equilibrium."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(4 / T, nonnegative=True)
    allocation = share(pool, capacity=ceiling * pool, grant=proportional)


channels = cell.stock(cytosol, "surface_aqp1_water_pores", U)
# Match AQP8 per-pore mobility as an illustrative abundance comparison.
exchange = water.WaterExchange(
    channels=channels, na_i=water.sodium_in, na_o=water.sodium_out,
    k_i=water.potassium_in, k_o=water.potassium_out, cl_i=water.chloride_in,
    cl_o=water.chloride_out, inside=water.inside, outside=water.outside,
).named("aqp1_water")
parts: tuple[Component, ...] = (
    exchange,
    WaterAccess(pool=water.inside).named("inside_water_access"),
    WaterAccess(pool=water.outside).named("outside_water_access"),
    synthesis(channels, 0 * U / T, source="Optional surface pulse in pore equivalents."),
    degradation(channels, 0.1 / T, source="Borrow AQP8 mean surface lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {channels: 0 * U}
