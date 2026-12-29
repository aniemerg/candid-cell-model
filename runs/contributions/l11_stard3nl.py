"""Late-endosomal tether choice changes ER contact availability.

Vary STARD3NL at matched newly translated VAPA, mobile OSBP and
VAPB. Compare Golgi PI4P exchange and VAPB-dependent sterol transfer.
Count either contact once in STARD3NL and in its own VAP total.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_vapb import VapContact, other
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_vapa_contact import vapa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternativeTether(VapContact):
    source = (
        "O95772 PMID 24105263 late endosome to ER FFAT tethering "
        "in HeLa cells. Use one available VAPA site as an alternative "
        "to VAPB. Borrow VAPB 1/(U T) encounter and 0.5/T release "
        "without assuming a preference. STARD3NL lacks a START domain "
        "so this contact does not itself transfer cholesterol."
    )


contact = cell.stock(cytosol, "vapa_stard3nl", U)
parts: tuple[Component, ...] = (
    Access(pool=other).named("stard3nl_vap_selection"),
    AlternativeTether(site=vapa, partner=other, contact=contact),
)
start: dict[Stock, Quantity] = {contact: 0 * U}
