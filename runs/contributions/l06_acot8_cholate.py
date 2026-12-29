"""At equal choloyl-CoA supply follow glycocholate and free glycine
as CoASH feedback limits hydrolysis. Sum cholate and glycocholate
with unprocessed thioester for the bile acid balance. Free cholate
stays local until export is resolved, separate from l05_ca24g.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_baat import choloyl, peroxisome
from runs.contributions.l06_acot8 import active, coa
from runs.contributions.l12_acot8 import ThioesterHydrolysis
from runs.nuclear_inventory import cell


class CholoylHydrolysis(ThioesterHydrolysis):
    source = (
        "Human-GEM MAR01660 RHEA:14542 reaction with UniProt O14734 "
        "bile acid substrate by similarity. Use shared peroxisomal "
        "enzyme and substrate location. Assume l06_acot8_cdca "
        "1/(U T) dilute clearance and 1 U CoASH half inhibition "
        "at low combined ester occupancy. Buffer H+ and water."
    )


cholate = cell.stock(peroxisome, "cholate", U)
parts: tuple[Component, ...] = (
    CholoylHydrolysis(enzyme=active, substrate=choloyl, acid=cholate, coa=coa),
)
start: dict[Stock, Quantity] = {cholate: 0 * U}
