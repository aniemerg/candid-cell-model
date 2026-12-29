"""PMID 23027862. Does Golgi capture of arriving GCNT1 depend
on allocation of PI4P-bound GOLPH3? Follow a pulse of folded
membrane GCNT1 with luminal catalytic domain and cytosolic tail.
Golgi arrival precedes either retention or effective redistribution
to ER, consistent with complex glycans on redistributed C2GnT1.
Assume one docking event commits an enzyme to the existing active
Golgi cohort. Treat MYO18A and tail engagements as temporally
separate. No claim of overlapping GOLPH3 binding sites.

With l10_st3gal1 direct GCNT1 delivery and preload withheld,
vary GOLPH3 at equal ER pulse. Compare core 2 vs sialylation and
ACTB contacts. Count one enzyme in every transit or resident state,
one coat while loaded and one GOLPH3:PI4P while captured.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_golph3 import Access, GolgiLink, docked
from runs.contributions.l10_st3gal1 import gcnt1
from runs.contributions.l11_copii import Budding, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GcntSorting(Component):
    source = (
        "Borrow 2 T unretained return from Golgi exit timescale, "
        "unresolved retrograde transport. Assume 1 T commitment "
        "after tail capture, releasing lipid-bound adaptor."
    )
    arrived: Stock = reads_amount(U)
    er: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    resident: Stock = reads_amount(U)
    retrieval = parameter(0.5 / T, nonnegative=True)
    commit = parameter(1 / T, nonnegative=True)
    recycle = flow(source=arrived, target=er, rate=retrieval * arrived)
    retain = cycle(rate=commit * occupied,
                   per_cycle=[move(1, occupied, resident), form(1, adaptor)], publish_extent=True)


er, loaded, transit, arrived, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_gcnt1", "copii_gcnt1", "outbound_gcnt1", "golgi_arriving_gcnt1", "pi4p_golph3_gcnt1",
))
parts: tuple[Component, ...] = (
    Budding(cargo=er, capacity=free, loaded=loaded, outbound=transit, arrived=arrived).named("gcnt1_exit"),
    GolgiLink(first=docked, second=arrived, pair=held).named("golph3_gcnt1_capture"),
    GcntSorting(arrived=arrived, er=er, occupied=held, adaptor=docked, resident=gcnt1),
    Access(pool=arrived).named("arriving_gcnt1_access"),
    Access(pool=held).named("docked_gcnt1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
