"""Q7Z699. PMC3123077 identifies SPRED1 Tyr420 as an SHP2
substrate and supports reduced Ras inhibition after removal.
In this optional pulse interpret the competent l05_spred1 sites
as already marked at experimental Tyr377 and Tyr420. Resolve
only the latter phosphate. Assume reset diminishes effective
membrane GAP recruitment over the pulse. No claim of a measured
change in affinity for NF1.

At fixed SPRED1 and SHP2 compare SHOC2 loading and DDR1 docking
as accessible substrate fraction rises. Count free, NF1-bound,
SHP2-bound and reset SPRED1. Each reset frees SHP2 and one Pi.
Protect NF1-occupied sites until spontaneous dissociation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_mvp import MvpEncounter, MvpHydrolysis, shp2, phosphate_c
from runs.contributions.l05_spred1 import adaptor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SpredCapture(MvpEncounter):
    source = (
        "Assume MVP-like encounter 1/(U T) for the fully exposed "
        "cohort and escape 0.5/T. Default to no assigned exposure."
    )


class SpredReset(MvpHydrolysis):
    source = "Borrow 1/T SHP2 hydrolysis with buffered water as in l01_mvp."


bound = cell.stock(cytosol, "spred1_py420_shp2", U)
reset = cell.stock(cytosol, "spred1_y420_reset", U)
capture = SpredCapture(first=adaptor, second=shp2, pair=bound, binding=0 / (U * T))
parts: tuple[Component, ...] = (
    capture, SpredReset(engaged=bound, enzyme=shp2, vault=reset, pi=phosphate_c),
    Access(pool=adaptor).named("spred1_free_access"),
    Access(pool=bound).named("spred1_shp2_access"),
)
start: dict[Stock, Quantity] = {bound: 0 * U, reset: 0 * U}
