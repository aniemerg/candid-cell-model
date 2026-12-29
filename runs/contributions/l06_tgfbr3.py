"""Compare Golgi arrival of betaglycan with and without let-7a.
Count one AGO2 and one TNRC6C per held message. Each committed
ribosome occupies one SEC61 site until the chain reaches the ER.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l06_secretory as entry, l11_copii as coat
from runs.contributions.l06_elavl1 import loaded
from runs.contributions.l06_vapa import FamilyCapture, scaffold
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class Let7Capture(FamilyCapture):
    source = (
        "Reactome 99 R-HSA-9839396, PMID 30467960. Select let-7a "
        "within the shared let-7 input. Borrow PTEN 1 T unit-input "
        "capture and release. Assume temporary initiation exclusion, "
        "with other guide effects and mRNA decay omitted."
    )


class ReceptorInsertion(entry.LuminalTransit):
    source = (
        "R-HSA-9839396. Pool signal processing and membrane insertion "
        "of TGFBR3 at the shared SEC61 site. Here the lumen port is "
        "ER membrane cargo. Borrow the 1 T unit-input transit and "
        "preassembled COPII slot convention. Buffer glycan supply."
    )


message, held, busy, er, coated, outbound, golgi = (
    cell.stock(cytosol, "tgfbr3_" + state, U) for state in (
        "mrna", "mrna_let7a_ago2_tnrc6c", "sec61_80s", "er", "copii", "outbound", "golgi",
    )
)
parts: tuple[Component, ...] = (
    Let7Capture(loaded=loaded, effector=scaffold, template=message, bound=held),
    Access(pool=loaded).named("let7_loaded_access"),
    # let-7a capture, ribosome commitment and the decay that came with
    # the Sp1-driven source in l07_tgfbr3_sp1 all draw the free message,
    # so its one sharing policy sits here with the owner.
    Access(pool=message).named("tgfbr3_mrna_access"),
    ReceptorInsertion(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=er),
    coat.Budding(cargo=er, capacity=coat.free, loaded=coated, outbound=outbound, arrived=golgi).named("tgfbr3_export"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, held, busy, er, coated, outbound, golgi)}
