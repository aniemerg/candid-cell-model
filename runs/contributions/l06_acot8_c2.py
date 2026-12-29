"""At equal ACAA1 flux compare CRAT use and cytosolic acetate
salvage as local CoASH changes. Count acetyl units across free
acetate on both sides, acetylcarnitine and acetyl-CoA. CoA stays
peroxisomal. Only free acetate can pass through this route.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_acy1 import acetate
from runs.contributions.l06_acot8 import active, coa
from runs.contributions.l08_acot4 import acetyl
from runs.contributions.l08_pxmp2_ketone import KetonePore, peroxisome, pore
from runs.contributions.l12_acot8 import ThioesterHydrolysis
from runs.nuclear_inventory import cell


class AcetylHydrolysis(ThioesterHydrolysis):
    source = (
        "Human-GEM 2.2 MAR03475 RHEA:20290. Select O14734 at low "
        "total ester occupancy. Transfer assumed 1/(U T) clearance "
        "and 1 U CoASH inhibition scale from l12_acot8, with buffered "
        "water and proton. No C2 preference inferred."
    )


class AcetatePassage(KetonePore):
    source = (
        "PMID 19352492 mouse peroxisomal small-solute pore. Assume "
        "access for human acetate as for acetoacetate, equal reference "
        "volumes and negligible potential, 0.25/(U T) per pore unit."
    )


local = cell.stock(peroxisome, "acetate", U)
parts: tuple[Component, ...] = (
    AcetylHydrolysis(enzyme=active, substrate=acetyl, acid=local, coa=coa),
    AcetatePassage(channel=pore, local=local, cyt=acetate),
)
start: dict[Stock, Quantity] = {local: 0 * U}
