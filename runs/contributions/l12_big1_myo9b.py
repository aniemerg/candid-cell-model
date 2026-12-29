"""PMID 15644318. BIG1 competes with RhoA for myosin IXb tail
binding. The reported biochemical IC50 of 0.06 micromolar does
not set a cellular binding constant in U. Model one mobile BIG1
per accessible cortical motor. Separate cortical from TGN access
by location, without inferring direct inhibition of GEF chemistry.

At fixed motor input compare RhoA-GTP hydrolysis and Golgi ARF1
exchange across BIG1 supply. Count the complex in both totals.
Assume release precedes motor departure and BIG1 recruitment to
ARL1. The original GAP route acts on unoccupied motors only.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_big1 import free
from runs.contributions.l12_myo9b import local
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailOcclusion(SkaPairing):
    source = "Borrow BIG1-ARL1 encounter 1/(U T) and 2 T residence for an optional cortical pulse."


bound = cell.stock(cytosol, "cortical_myo9b_big1", U)
parts: tuple[Component, ...] = (
    Access(pool=local).named("cortical_myo9b_access"),
    Access(pool=free).named("free_big1_access"),
    TailOcclusion(first=local, second=free, pair=bound),
)
start: dict[Stock, Quantity] = {bound: 0 * U}
