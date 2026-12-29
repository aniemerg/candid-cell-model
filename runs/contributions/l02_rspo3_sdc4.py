"""PMID 21397842. Transfer the direction of RSPO3-dependent
SDC4 internalization from Xenopus to a permissive human surface.
Use a sulfated SDC4 cohort distinct from the generic RNF43-associated
sites. Assume a mobile tail without ACTN1 and compatible Wnt context.
No direct AP2 contact, exosome output or PCP readout inferred.

Vary extracellular RSPO3 and compare ACTN1 anchoring and LGR6
capture. One SDC4 and RSPO3 per occupied or entered state, one
neck per captured state. Scission spends one GTP and carries a bud
into the coated membrane pool. Stop before receptor recycling.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l11_kiaa0319 as pit
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l06_rspo3 import outside
from runs.contributions.l06_sdc4_actn1 import tail
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SyndecanEntry(pit.DirectSelection):
    source = "Assume accessory factors permit entry into one shared clathrin neck using KIAA0319 transit rates."


surface, captured, internal = states = tuple(cell.stock(cytosol, label, U) for label in (
    "rspo3_sdc4_surface", "rspo3_sdc4_neck", "internal_rspo3_sdc4",
))
parts: tuple[Component, ...] = (
    # Assume unit association and 2 T escape as for other transient surface contacts.
    SkaPairing(first=outside, second=tail, pair=surface).named("rspo3_sdc4_bind"),
    Access(pool=surface).named("rspo3_sdc4_access"),
    SyndecanEntry(surface=surface, pit=pit.neck, captured=captured, internal=internal, membrane=pit.bud,
                  patch=pit.coated, epsin=pit.membrane, coat=pit.lattice, adaptor=pit.amph, team=pit.dynamin,
                  donor=pit.gtp, released=pit.gdp, pi=pit.phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
