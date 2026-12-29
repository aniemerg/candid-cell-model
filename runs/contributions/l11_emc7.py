"""Compare supplemental EMC7 translation at fixed EMC3/6 pairs.

Trace SEC61 occupancy alongside EMC1 delivery and eventual client
insertion. Each busy unit holds a channel and ribosome. Include one
EMC7 per complete allotment from the EMC3/6/7 state onward.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l06_secretory as entry, translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_emc1 import EmcOneInsertion
from runs.contributions.l11_emc6 import seven
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EmcSevenInsertion(EmcOneInsertion):
    source = (
        "Q9NPA0 type I membrane EMC7, PDB 6WW7 human EMC. Assume "
        "SEC61 insertion and rapid luminal maturation, borrowing the "
        "EMC1 channel occupancy of 1 T and 1/(U² T) encounter. "
        "Restrict to the full-composition cohort of l11_emc6."
    )


message, inactive, busy = states = tuple(cell.stock(cytosol, name, U) for name in (
    "emc7_mrna", "inactive_emc7_mrna", "emc7_sec61_80s"))
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("emc7_decay"),
    EmcSevenInsertion(template=message, channel=entry.site, ribosome=entry.free, complex_=busy, lumen=seven),
    Access(pool=seven).named("emc7_assembly_or_loss"),
    degradation(seven, 0.2 / T, source=(
        "Assume 5 T orphan lifetime as for EMC1. PMID 29449567 Data 2 row 1452 "
        "hepatocyte half-lives 30.285 and 25.8 h do not isolate the free form."
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
