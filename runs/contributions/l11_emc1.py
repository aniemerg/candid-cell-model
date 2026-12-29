"""Compare EMC1 message doses with matched EMC4, EMC10, EMC5,
EMC2 and EMC8. Trace soluble cargo competition for SEC61 and eventual
tail-anchor capture. Count one channel and ribosome per busy unit.
Follow one EMC1 through staged reservations and final insertase use.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions import l06_secretory as entry, translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_emc4 import other
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EmcOneInsertion(entry.LuminalTransit):
    source = (
        "Q8N766 type I ER protein. Assume SEC61 transit including "
        "targeting, signal removal and rapid lumenal maturation with "
        "buffered modification donors. Borrow 1 T channel occupancy "
        "and 1/(U² T) capture from soluble cargo."
    )


class LumenalScaffold(Component):
    source = (
        "Human EMC PDB 7ADO, one EMC1 per complete assembly. Reserve "
        "one EMC3/6/7 set, then count EMC4 and EMC10 separately before "
        "EMC5. No order or stability of isolated intermediates inferred. "
        "Borrow 1 T association at 1 U partners from EMC5."
    )
    free: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    allocated: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=pairing * free * remainder,
                     per_cycle=[move(1, free, allocated), spend(1, remainder)], publish_extent=True)


message, inactive, busy, inserted, remainder = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "emc1_mrna", "inactive_emc1_mrna", "emc1_sec61_80s", "er_free_emc1", "er_emc3_6_7_allotments",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("emc1_decay"),
    EmcOneInsertion(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=inserted),
    LumenalScaffold(free=inserted, remainder=remainder, allocated=other),
    Access(pool=inserted).named("emc1_assembly_or_loss"),
    degradation(inserted, 0.2 / T, source="Borrow 5 T free EMC5 lifetime. Hepatocyte totals "
                "84.802/75.862 h (PMID 29449567 Data 2 row 1450) cannot set orphan lifetime in T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
