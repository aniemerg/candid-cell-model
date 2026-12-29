"""At fixed EMC3 and EMC7, vary EMC6 translation and follow SEC61
occupancy and subsequent tail-anchor insertion in the shared EMC.
Count one EMC6 and EMC3 from paired through client-loaded states.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_secretory as entry, translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_emc1 import LumenalScaffold, remainder
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EmcSixInsertion(entry.LuminalTransit):
    source = (
        "Q9BV81 multipass ER EMC6. Use SEC61 availability as a proxy "
        "for cotranslational entry. Output represents membrane insertion, "
        "with all helices counted in one 1 T channel residence and "
        "1/(U² T) targeting as for EMC1. No soluble lumenal product."
    )


class VestibulePair(LumenalScaffold):
    source = (
        "PMID 32439656 human nanodisc EMC. EMC3 and EMC6 form the "
        "hydrophilic vestibule. Reserve one each at the existing 1 T "
        "unit encounter scale. No activity attributed to partial sets."
    )


class EmcSevenEntry(LumenalScaffold):
    source = (
        "PDB 6WW7 human EMC. Reserve one EMC7 with paired EMC3/6 "
        "before the EMC1 allotment. Borrow 1/(U T) EMC1 encounter "
        "without implying a required assembly order."
    )


message, inactive, busy, six, three, seven, pair = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "emc6_mrna", "inactive_emc6_mrna", "emc6_sec61_80s", "er_free_emc6",
        "er_free_emc3", "er_free_emc7", "er_emc3_emc6",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("emc6_decay"),
    EmcSixInsertion(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=six),
    VestibulePair(free=six, remainder=three, allocated=pair),
    EmcSevenEntry(free=seven, remainder=pair, allocated=remainder),
    Access(pool=six).named("emc6_assembly_or_loss"),
    degradation(six, 0.2 / T, source="Borrow EMC1 unassembled lifetime of 5 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
