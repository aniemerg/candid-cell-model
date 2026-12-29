"""At fixed EMC10, EMC5, EMC2 and EMC8 input compare tail-anchor insertion
with and without supplemental EMC4 message. Begin with no spare complete
partner sets. Count each translated chain in nascent, inserted, lost,
partner, membrane and mature states including occupied complexes. Only
the supplemental canonical assemblies depend on this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import translation as tr
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_mmgt1 import EmcFiveEntry
from runs.contributions.l11_emc10 import sets
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class EmcFourEntry(EmcFiveEntry):
    source = (
        "Q5J8M3 PMID 29242231 for insertase function, PDB 7ADO for "
        "human EMC composition. Count one EMC4 with one set of EMC1, "
        "3, 6, 7 before EMC10 and MMGT1 accounting. A stoichiometric "
        "reservation, no claim of sequential physical assembly or "
        "inactivity of all partial complexes. Assume EMC4 insertion "
        "independent of mature EMC, borrowing MMGT1 1 T targeting "
        "and 1/(U T) association without a measured human rate."
    )


message, inactive, engaged, chain, inserted, other = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "emc4_mrna", "inactive_emc4_mrna", "emc4_ribosomes", "nascent_emc4",
        "er_free_emc4", "er_emc1_3_6_7_allotments",
    )
)
parts: tuple[Component, ...] = (
    tr.MessageDecay(message=message, inactive=inactive).named("emc4_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=chain).named("translate_emc4"),
    EmcFourEntry(chain=chain, inserted=inserted, partners=other, membrane=sets),
    Access(pool=inserted).named("emc4_assembly_or_loss"),
    degradation(inserted, 0.2 / T, source="Assume the same 5 T lifetime as free MMGT1."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
