"""MAP2c occupancy in a developing neurite before mature polarization.

P11137. PMID 3463956 maps overlapping MAP2/tau contacts on beta
tubulin in a mammalian peptide assay. PMC5518172 discusses MAP2c
during axon formation and exclusion of MAP2 from mature axons.
Use the nascent axonal lattice only in that early context. Assume
a common effective footprint with tau. No claim of equal affinity.

At equal nascent lattice and tau input, vary local MAP2c and compare
tau capture and remaining MAP7D2 access. Include occupied sites in
both track and MAP2c totals. Keep this pulse out of mature axons.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l07_mark1 import bare
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EarlyLatticeContact(TransContact):
    source = (
        "Reuse reversible 1:1 contact arithmetic. Match l07_mark1 tau "
        "association 1/(U T) and 2 T residence to isolate availability."
    )


free = cell.stock(cytosol, "early_neurite_map2c", U)
bound = cell.stock(cytosol, "map2c_nascent_track", U)
parts: tuple[Component, ...] = (EarlyLatticeContact(receptor=free, sites=bare, occupied=bound),)
start: dict[Stock, Quantity] = {free: 0 * U, bound: 0 * U}
