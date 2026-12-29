"""At matched MMP7 and MMP3 input vary TIMP1 message supply.
Compare cadherin shedding and proMMP9 availability. Count all mature
extracellular TIMP1 states including ternary complexes in l06_timp1.
Each inhibited state holds one MMP7, each loaded cargo one COPII unit,
each busy one SEC61 and one ribosome.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_secretory as entry, translation as tr
from runs.contributions.l01_mmp7 import active
from runs.contributions.l06_timp1 import free, InhibitorCapture
from runs.contributions.l11_copii import Budding, SurfaceDelivery, free as capacity
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class MatrilysinBlock(InhibitorCapture):
    source = (
        "P01033. PMC12167790 purified human MMP7 inhibition assays. "
        "Use a single representative folded TIMP1 glycoform occupying "
        "one active site. Borrow MMP3 1/(U T) capture, 0.1/T escape "
        "rather than converting assay Ki to stock units. Assume only "
        "free extracellular TIMP1 can enter, with both partners protected "
        "from clearance until release. No proMMP9 ternary branch for MMP7."
    )


class TimpSupply(entry.LuminalTransit):
    source = (
        "P01033 secreted inhibitor. Assume classical SEC61 entry, "
        "signal processing and rapid folding with buffered modifiers. "
        "Borrow soluble 1 T transit and membrane cargo COPII handling "
        "with permissive luminal loading, 2 T effective secretion delay "
        "from l11_copii. No plasma membrane retention."
    )


message, inactive, busy, er, loaded, outbound, golgi, held = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "timp1_mrna", "inactive_timp1_mrna", "timp1_sec61_80s", "er_timp1", "loaded_copii_timp1",
        "outbound_timp1", "golgi_timp1", "extracellular_timp1_mmp7",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("timp1_decay"),
    TimpSupply(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=er),
    Budding(cargo=er, capacity=capacity, loaded=loaded, outbound=outbound, arrived=golgi).named("timp1_export"),
    SurfaceDelivery(arrived=golgi, exposed=free).named("timp1_secretion"),
    MatrilysinBlock(core=free, partner=active, bound=held, off=0.1 / T),
    degradation(free, 0.05 / T, source="Assume free pericellular loss on the MMP7 20 T scale."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
