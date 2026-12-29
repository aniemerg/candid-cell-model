"""R-HSA-6806629. Lateral pairing in a late epidermal bundle.

PMID 15373777 and PMID 7687298 support bundled keratin and
filaggrin-mediated aggregation. Select a K1/K10 pulse after initial
filaggrin capture at a plaque. Count one additional accessible contact
on a neighboring filament to represent a single lateral interface.
This minimal valency is an assumption, not a bundle size estimate.

At fixed DSC2 and K10 vary K1 and compare periplakin retention and
free FLG. Each interface retains one DSC2, one mature FLG and two
contact sites. The packed keratin inventory already records both
footprints. No extra polymer is formed or consumed by association.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l01_flg import decorated
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ppl import accessible
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BundleInterface(TransContact):
    source = (
        "Assume local neighboring contact availability follows the "
        "shared free sites. Reuse initial FLG association 1/(U T) "
        "and dissociation 0.4/T before irreversible maturation."
    )


paired = cell.stock(cytosol, "filaggrin_dsc2_lateral_interface", U)
parts: tuple[Component, ...] = (
    BundleInterface(receptor=decorated, sites=accessible, occupied=paired, dissociation=0.4 / T),
    Access(pool=decorated).named("flg_tonofilament_access"),
)
start: dict[Stock, Quantity] = {paired: 0 * U}
