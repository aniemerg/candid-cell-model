"""Q14C87, PMID 33726789. Human TMEM132D cytoplasmic domain
interacts with NAP1 in a two-hybrid assay. Neuronal evidence from
C. elegans supports WRC inhibition. Test reversible partitioning
before complex completion without assuming assembled WRC breakdown.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_brk1 import nap
from runs.contributions.l02_nrxn2 import TransContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NapRetention(TransContact):
    source = (
        "Assume one accessible membrane tail holds one NCKAP1 "
        "away from ABI1 completion and CYFIP1 pairing. Match BRK1 "
        "completion at 1/(U T) and assume 2 T residence."
    )


free = cell.stock(cytosol, "neuronal_tmem132d", U)
held = cell.stock(cytosol, "tmem132d_nckap1", U)
parts: tuple[Component, ...] = (
    NapRetention(receptor=free, sites=nap, occupied=held),
)
# Vary tail input with nascent WAVE1 and compare Rac3-dependent
# branching. Include held and NCKAP1-CYFIP1 in the NCKAP1 balance.
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
