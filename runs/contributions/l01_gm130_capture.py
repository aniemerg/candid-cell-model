"""Mitotic GM130 contact with polymer competes with TPX2 handoff.

PMID 26165940 Fig 6 reports spindle association and direct
microtubule capture by the GM130 N-terminal region. In a population
of nearby Golgi sites assume that a free site may capture polymer
while other sites retain importin. Exclude simultaneous occupancy
of one site as a limiting case, without inferring allostery.

Compare TPX2 release and soluble dimer return at fixed Golgi and
kinase input. Count one GM130 site and one polymer dimer footprint
per contact. No additional nucleation or filament mass is created.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_golga2 import golgin
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MitoticCapture(TransContact):
    source = (
        "Borrow GM130 handoff encounter 1/(U T) and MAP4 residence "
        "2 T. Assume a protected footprint until dissociation."
    )


held = cell.stock(cytosol, "mitotic_gm130_polymer_contact", U)
parts: tuple[Component, ...] = (
    MitoticCapture(receptor=golgin, sites=polymer, occupied=held).named("gm130_capture"),
    Access(pool=golgin).named("mitotic_gm130_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
