"""BBS4-bearing coat retention of satellite CEP290.

PMID 23943788 reports BBS4-dependent association with CEP290 and
loss of satellite enrichment when BBSomes are depleted, with distal
localization still possible. Assume slower escape via reversible
capture at PCM1 before gate admission. Leave the preexisting direct
distal installation route intact. Use only completed cytosolic coats.

Compare satellite residence and gate delivery across CEP290 pulses.
One retained unit contains one entire coat including BBS4 and one
PCM1-associated CEP290. FSD1 stabilization remains a competing route.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_bbsome import assembled
from runs.contributions.l01_cep290 import satellite
from runs.contributions.l02_nrxn2 import TransContact
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteCoat(TransContact):
    source = (
        "Assume 1/(U T) local encounter, 2 T residence and obligatory "
        "release before ordinary 1 T satellite departure. Reuse "
        "existing satellite and pre-gate coat allocation."
    )


held = cell.stock(cytosol, "satellite_cep290_bbs4_coat", U)
parts: tuple[Component, ...] = (
    SatelliteCoat(receptor=assembled, sites=satellite, occupied=held).named("bbs4_cep290_satellitecoat"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
