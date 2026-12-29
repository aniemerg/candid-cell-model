"""MAR03009 RHEA:40104. Both C27 bile side chain and pristanate
shortening supply peroxisomal propionyl-CoA. One hydrolysis frees
one CoA for further SCPx cleavage and increases product inhibition
of other ACOT8 reactions. Retain free C3 in the peroxisome until
export is resolved, distinct from the matrix ACSS3 substrate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_scpx import propionyl
from runs.contributions.l12_acot8 import ThioesterHydrolysis, active, coa, peroxisome
from runs.nuclear_inventory import cell


class PropionylRelease(ThioesterHydrolysis):
    source = (
        "O14734. Assume dilute substrates and transfer the ACOT8 "
        "long-chain 1/(U T) slope and 1 U CoASH inhibition midpoint "
        "to C3. Mouse PTE-2 PMID 11673457 supports feedback direction. "
        "No measured human chain preference assumed."
    )


acid = cell.stock(peroxisome, "propionate", U)
parts: tuple[Component, ...] = (
    PropionylRelease(enzyme=active, substrate=propionyl, acid=acid, coa=coa).named("propionate_propionylrelease"),
)
start: dict[Stock, Quantity] = {acid: 0 * U}
