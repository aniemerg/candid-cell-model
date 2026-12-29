"""Q9UH65. PMC3789966 supports SWAP-70 PH-domain recognition of
PIP3 and nonmuscle actin bundling. Isolate the membrane-recruited
fraction. Test protection from cofilin-mediated return through
physical occupation of ACTB rather than a cofilin enzyme reaction.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.destinations import filament
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_xirp2 import XinCoverage
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CorticalRecruitment(TransContact):
    source = (
        "One available PH contact per effective SWAP70 oligomer. "
        "Assume 1/(U T) binding and 2 T residence, leaving lipid "
        "unavailable for other effectors until actin release."
    )


class CorticalBundle(XinCoverage):
    source = (
        "Assume one ACTB per contacted filament, two contacts per "
        "bundle. Borrow 1/(U T) capture with 2 and 4 T mean dwell "
        "for single and double contacts from the Xin approximation."
    )


free, recruited, single, bridge = states = tuple(cell.stock(cytosol, label, U) for label in (
    "available_swap70_oligomer", "pip3_swap70", "pip3_swap70_actb", "pip3_swap70_actb_pair",
))
parts: tuple[Component, ...] = (
    CorticalRecruitment(receptor=free, sites=pip3, occupied=recruited),
    Access(pool=recruited).named("swap70_cortical_access"),
    CorticalBundle(mobile=recruited, polymer=filament, single=single, reinforced=bridge),
)
# Vary SWAP70 at equal lipid input. Compare ARAP1 recruitment and
# monomer return. Each membrane state holds one PIP3. The ACTB
# contribution is single plus twice bridge.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
