"""R-HSA-9762246 ligand supply, PMID 28740178. l05_cdh11_release
owns canonical CDH11 capture and beta departure. PMC3091183
supports extracellular ANGPTL4 processing by proprotein convertases.
Choose surface PACE4 (PCSK6) and one cleavage per secreted chain.
Assume accessible pericellular retention, rapid C-terminal fragment
release and no further N-terminal processing. Count chain equivalents
irrespective of upstream oligomerization.

Vary PCSK6 arrival at fixed mature ER cargo and compare CDH11
ligand occupancy and cytosolic CTNNB1. Count one N and one C end
per intact chain, including enzyme-bound substrate, and one of each
fragment after cleavage. Include the C end in receptor complexes.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_pcsk6 import enzyme
from runs.contributions.l05_cdh11_release import cang
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free
from runs.contributions.l11_gas6 import GlaProcessing
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SurfaceAngptl4(GlaProcessing):
    source = "Borrow PCSK6 unit encounter and 1 T cut, buffered water and bulk COPII/Golgi transit."


er, loaded, outbound, golgi, outside, held, nterm = states = tuple(
    cell.stock(cytosol, "angptl4_" + name, U)
    for name in ("er", "copii", "outbound", "golgi", "outside_intact", "pcsk6_bound", "outside_n")
)
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=outbound, arrived=golgi).named("angptl4_export"),
    SurfaceDelivery(arrived=golgi, exposed=outside).named("angptl4_secretion"),
    SurfaceAngptl4(pro=outside, enzyme=enzyme, held=held, mature=cang, peptide=nterm),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
