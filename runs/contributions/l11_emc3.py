"""At equal EMC6 and EMC7 message input compare soluble client
transit and supplemental EMC assembly with and without EMC3 message.
Count busy in channel and ribosome totals. Count one EMC3 per inserted
chain, paired vestibule and subsequent allotment or complete complex.
Keep baseline bulk insertase replacement separate.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_secretory as entry, translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_emc6 import EmcSixInsertion, three
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EmcThreeInsertion(EmcSixInsertion):
    source = (
        "Q9P0I2, PDB 7ADO human EMC3, PMID 32439656 shared EMC3/6 "
        "vestibule. As for EMC6 use one SEC61 channel and one ribosome "
        "through effective multipass insertion. Assume 1/(U² T) "
        "targeting and 1 T transit independent of mature EMC. Product "
        "is the existing membrane-integrated unpaired EMC3 stock."
    )


message = cell.stock(cytosol, "emc3_mrna", U)
inactive = cell.stock(cytosol, "inactive_emc3_mrna", U)
busy = cell.stock(cytosol, "emc3_sec61_80s", U)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("emc3_decay"),
    EmcThreeInsertion(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=three),
    Access(pool=three).named("emc3_assembly_or_loss"),
    degradation(three, 0.2 / T, source="Borrow EMC6 orphan lifetime of 5 T. Hepatocyte total "
                "half-lives 68.959 and 67 h (PMID 29449567 Data 2 row 5798) lack form and T mapping."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (message, inactive, busy)}
