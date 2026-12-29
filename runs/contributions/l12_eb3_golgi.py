"""PMID 28814570, mammalian cells. EB1/EB3–myomegalin contributes
to Golgi attachment of CAMSAP2-stabilized microtubules. Resolve
the EB3 contribution to retention on the existing tether. Baseline
attachment absorbs EB1. No inference of direct CAMSAP2 binding.

At fixed myomegalin compare total Golgi-bound ends and CLIP170
loading with and without the EB3 contact. Count each stabilized
tether as an intact l12_camsap2 anchor and one EB3 dimer. No extra
dimer of tubulin is reserved for this membrane contact.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l12_camsap2 import anchored
from runs.contributions.l12_mapre3 import eb3
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EB3Tether(BAF45Binding):
    source = (
        "Assume one mobile EB3 dimer per myomegalin contact with "
        "1/(U T) association and 2 T residence, as for myomegalin "
        "loading. Assume this tether must open before detachment "
        "or capture by CCDC170. Overlapping local visits unresolved."
    )


held = cell.stock(cytosol, "eb3_myomegalin_camsap2_golgi_end", U)
parts: tuple[Component, ...] = (EB3Tether(scaffold=anchored, partner=eb3, assembled=held),)
start: dict[Stock, Quantity] = {held: 0 * U}
