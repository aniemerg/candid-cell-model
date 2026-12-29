"""R-HSA-8944216 P39059. PMC7852327 reports human collagen XV
bearing chondroitin and heparan sulfate. Both use the same linker.
Track one representative accessible serine per alpha1(XV) chain.
Predicted attachment motifs are not measured occupancy. Leave final
glycan class to downstream processes. No tissue-specific CS:HS ratio.

At fixed type IX inputs, added XV competes first for coat, then
for UDP-Xyl through XT-I/II. Count three chains per trimer including
presented backbones. Site stocks represent a separate modification
balance and contribute no extra collagen chains.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_col12a1 import TypeXIISites
from runs.contributions.l02_xylt2 import site
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXVTrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944216. Assume type III scale, 1 U/T at 3 U mature chains."


class TypeXVSites(TypeXIISites):
    source = "PMC7852327. Borrow type XII presentation time 1 T and three sites per trimer."


chain, folded, loaded, outbound, golgi, presented = states = tuple(
    cell.stock(cytosol, "col15a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "presented")
)
parts: tuple[Component, ...] = (
    TypeXVTrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xv_export"),
    TypeXVSites(cargo=golgi, presented=presented, acceptor=site),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
