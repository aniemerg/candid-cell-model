"""R-HSA-1878002, PMC3359141. Human decorin has one GAG
attachment site. Supply an optional still-unmodified prodecorin
cohort to XYLT1/2 through SEC61 and COPII. Assume accessible
serine on arrival. Use the shared linker kinetics as a reporter,
without claiming the bikunin peptide affinity for decorin. Choose
a chondroitin-compatible cohort without EXTL3 input. Identity is
pooled after entry. Do not credit mature extracellular decorin.
Compare competing COPII uptake and Golgi UDP-Xyl use at matched
template. One potential site per completed chain, one per linker.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_secretory as entry, l11_copii as coat
from runs.contributions.l02_xylt2 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DecorinEntry(entry.LuminalTransit):
    source = (
        "Borrow soluble cargo 1/(U² T) initiation and 1 T transit, "
        "including signal removal and folding. Retain the propeptide "
        "and buffer unrelated N-glycan maturation."
    )


message, busy, precursor, loaded, outbound = states = tuple(cell.stock(cytosol, name, U) for name in (
    "dcn_template", "dcn_sec61_80s", "er_prodecorin", "copii_prodecorin", "outbound_prodecorin",
))
parts: tuple[Component, ...] = (
    DecorinEntry(template=message, channel=entry.site, ribosome=entry.free,
                 complex_=busy, lumen=precursor),
    coat.Budding(cargo=precursor, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=site).named("prodecorin_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
