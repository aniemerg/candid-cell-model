"""P21941, PMID 20729554. Recombinant unglycosylated M1A1
showed greater type II affinity. Compare one exposed arm per
MATN1 assembly in Zn-permissive cartilage. Supply other arms and
sites implicitly. Both forms reach the matrix. This extrapolation
does not assign trimer avidity from isolated domains.

At fixed input vary OST-A and compare COMP pairing. Count one
tracked MATN1 per stage and one type II trimer in each contact.
A successful transfer returns one carrier. Subsequent glycan
processing is buffered and preserves occupancy.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l02_bgn import ProteoglycanRetention
from runs.contributions.l02_cdh1_ost import CadherinWindow, active, donor, carrier
from runs.contributions.l02_col2a1 import fibril
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MatrilinWindow(CadherinWindow):
    source = "Assume CDH1 unit transfer rates and 1 T access window. Misses still exit ER."


class MatrilinContact(ProteoglycanRetention):
    source = (
        "Borrow biglycan 1/(U T) capture and 4 T residence for bare "
        "A1. Assume 2 T with glycan to represent direction alone."
    )


chain = cell.stock(cytosol, "matn1_a1_exposed", U)
occupied = cell.stock(cytosol, "matn1_a1_osta", U)
bare, marked = (tuple(cell.stock(cytosol, "matn1_" + tag + "_" + stage, U)
                      for stage in ("er", "loaded", "outbound", "golgi", "matrix", "on_ii"))
                for tag in ("bare", "marked"))
parts: tuple[Component, ...] = (
    MatrilinWindow(chain=chain, enzyme=active, occupied=occupied, donor=donor,
                   carrier=carrier, modified=marked[0], missed=bare[0]),
    *(part for tag, x, off in (("bare", bare, 0.25), ("marked", marked, 0.5)) for part in (
        Budding(cargo=x[0], capacity=free, loaded=x[1], outbound=x[2],
                arrived=x[3]).named("matn1_export_" + tag),
        SurfaceDelivery(arrived=x[3], exposed=x[4]).named("matn1_secretion_" + tag),
        MatrilinContact(core=x[4], partner=fibril, bound=x[5], off=off / T).named("matn1_ii_" + tag),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (chain, occupied, *bare, *marked)}
