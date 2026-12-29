"""R-HSA-8944254. PMID 12145293 identifies collagen XXVI through
mouse HSP47 interaction and reports extracellular accumulation in
testis and ovary. Restrict to an optional gonadal input. Extrapolate
the interaction to human ER sorting without requiring chaperone
occupancy for all trimers or assigning a measured export advantage.

Compare free HSP47 and procollagen III handoff with equal type III
input. One held trimer carries three COL26A1 and one HSP47. A loaded
trimer instead ties up one coat slot. Include secreted in chain totals.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_hsp47 import TripleHelixSorting, active
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXXVITrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944254. Borrow type III 1 U/T association at 3 U chains."


class TypeXXVISorting(TripleHelixSorting):
    source = (
        "PMID 12145293. Assume type III 1/(U T) HSP47 capture and 2 T "
        "unassisted residence with a provisional 1.5-fold export advantage."
    )


chain, folded, held, loaded, outbound, golgi, secreted = states = tuple(
    cell.stock(cytosol, "col26a1_" + label, U)
    for label in ("er_chain", "er_trimer", "hsp47_bound", "loaded", "outbound", "golgi", "matrix")
)
parts: tuple[Component, ...] = (
    TypeXXVITrimer(chain=chain, trimer=folded),
    TypeXXVISorting(free=active, folded=folded, held=held, coat=free, loaded=loaded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xxvi_export"),
    SurfaceDelivery(arrived=golgi, exposed=secreted).named("type_xxvi_delivery"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
