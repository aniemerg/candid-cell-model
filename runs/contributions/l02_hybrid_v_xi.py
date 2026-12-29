"""CPX-1752 inferred human variant 3. Choose one chain of each
type in a coexpressing matrix pulse. Distinguish CPX-1751 which
takes two COL11A1. Compare type V BMP1 capture and type II/XI
alignment across matched COL5A1 and COL5A2 pulses. Every variant
state holds one of each chain. Only loaded holds a COPII slot.
Stop at extracellular trimer without assigning fibril specificity.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col5a1 import a1, a2
from runs.contributions.l02_col7_export import TypeVIISecretion
from runs.contributions.l02_col9a1 import ThreeCollagenChains
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_copii import Budding, free
from runs.contributions.l12_col11 import xi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HybridThree(ThreeCollagenChains):
    source = "Borrow heterotrimeric XI 1/(U² T) association with maturation implicit."


class HybridTransit(TypeVIISecretion):
    source = "Borrow type XI 2 T secretion and one effective coat slot per trimer."


trimer, loaded, outbound, golgi, outside = states = tuple(
    cell.stock(cytosol, "cpx1752_" + name, U) for name in (
        "er", "loaded", "outbound", "golgi", "secreted",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=a1).named("col5a1_hybrid_access"),
    HybridThree(first=xi, second=a1, third=a2, trimer=trimer),
    Budding(cargo=trimer, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("cpx1752_export"),
    HybridTransit(cargo=golgi, secreted=outside),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
