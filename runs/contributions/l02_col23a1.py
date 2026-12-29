"""R-HSA-8944220. PMID 17627939 identifies Golgi/TGN cleavage
of collagen XXIII and protection of the surface fraction in rafts.
Resolve this early partition for a conditional human cohort. Omit
later surface cleavage. Mouse lung and brain proportions do not
calibrate this model.

With equal COL13A1 input, raising COL23A1 can delay XIII shedding
through shared FURIN occupancy. Count each held complex once toward
total protease and once toward its cargo. Three membrane stubs per
released trimer, including ectodomains still awaiting secretion.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_col13a1 import TypeXIIIShedding
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXXIIITrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944220. Assume 1 U/T at 3 U membrane-inserted COL23A1."


class TypeXXIIIShedding(TypeXIIIShedding):
    source = (
        "PMID 17627939. Borrow type XIII 1/(U T) encounter, 3 T "
        "committed processing, 2/T cargo access and 2 T exit time."
    )


chain, folded, loaded, outbound, golgi, held, surface, lumen, remnant, released = states = tuple(
    cell.stock(cytosol, "col23a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "bound_furin",
                  "surface", "luminal_ectodomain", "golgi_stub", "released")
)
parts: tuple[Component, ...] = (
    TypeXXIIITrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xxiii_export"),
    TypeXXIIIShedding(enzyme=furin, cargo=golgi, held=held, surface=surface,
                      lumen=lumen, remnant=remnant, released=released),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
