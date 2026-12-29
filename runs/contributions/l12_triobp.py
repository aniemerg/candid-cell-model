"""Q9H2D6 isoform 1. PMID 11148140 supports Tara binding and
stabilizing filamentous actin. PMID 18194665 motivates the shared
HECTD3 route. Compare tetraubiquitinated Tara and exposed filament
with matched Tara input and varying HECTD3. Include one unmodified
Tara and one polymer ACTB equivalent in each protected contact.
All ubiquitin transfer and protein loss stay with l09_hectd3.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.destinations import filament
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_hectd3 import stages
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TaraProtection(BAF45Binding):
    source = (
        "Assume one local contact per Tara, preventing actin loss "
        "and delaying HECTD3 access until release. Restrict binding "
        "to untagged protein as a limiting localization hypothesis. "
        "Match 1/(U T) initial tag encounter and assume four T "
        "residence like a protected IPP contact."
    )


held = cell.stock(cytosol, "tara_protected_polymer", U)
parts: tuple[Component, ...] = (
    TaraProtection(scaffold=filament, partner=stages[0], assembled=held, release=0.25 / T),
    Access(pool=stages[0]).named("untagged_tara_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
