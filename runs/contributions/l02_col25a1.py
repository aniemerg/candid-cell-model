"""R-HSA-8944250. PMID 11927537 reports oligomeric recombinant
human COL25A1 and furin-dependent ectodomain secretion. Select a
transient myogenic cohort (mouse context doi:10.1038/s41598-019-42296-6).
Borrow the type XXIII Golgi location for the modeled cleavage window.

One occupied trimer holds one shared furin. Compare free enzyme for
other secretory cargo at fixed delivery and increasing COL25A1.
Count three chains per intact trimer and three stubs per cleaved
trimer, including soluble cargo still in the Golgi.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_col3a1 import ProcollagenHomotrimer
from runs.contributions.l02_col13a1 import TypeXIIIShedding
from runs.contributions.l06_cdh1_cleavage import furin
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TypeXXVTrimer(ProcollagenHomotrimer):
    source = "R-HSA-8944250. Assume 1 U/T at 3 U inserted COL25A1."


class TypeXXVShedding(TypeXIIIShedding):
    source = (
        "PMID 11927537. Assume the type XIII 1/(U T) encounter, 3 T "
        "three-cut residence, 2/T free cargo access and 2 T exit."
    )


chain, folded, loaded, outbound, golgi, held, surface, lumen, remnant, released = states = tuple(
    cell.stock(cytosol, "col25a1_" + label, U)
    for label in ("er_chain", "er_trimer", "loaded", "outbound", "golgi", "bound_furin",
                  "surface", "luminal_ectodomain", "golgi_stub", "released")
)
parts: tuple[Component, ...] = (
    TypeXXVTrimer(chain=chain, trimer=folded),
    Budding(cargo=folded, capacity=free, loaded=loaded, outbound=outbound,
            arrived=golgi).named("type_xxv_export"),
    TypeXXVShedding(enzyme=furin, cargo=golgi, held=held, surface=surface,
                    lumen=lumen, remnant=remnant, released=released),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
