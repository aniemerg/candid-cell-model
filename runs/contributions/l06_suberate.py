"""MAR06777 RHEA:40588. Compare suberate and adipate from the same
C12 pulse. Hydrolysis at C8 avoids one further oxygen and NAD+ debit,
releases CoA and forgoes one acetyl-CoA relative to C6 termination.
Free suberate is retained locally pending transport evidence.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_dca12 import DiacidHydrolysis, c8, stock
from runs.contributions.l06_acot8 import active, coa


class SuberateRelease(DiacidHydrolysis):
    source = (
        "O14734 MAR06777. Interpolate identical dilute 1/(U T) activity "
        "and 1 U CoASH feedback between C6 and C12 models. PMID 16141203 "
        "supports ACOT8 action on medium-chain diacid esters."
    )


acid = stock("suberate")
parts: tuple[Component, ...] = (
    SuberateRelease(enzyme=active, substrate=c8, acid=acid, coa=coa),
)
start: dict[Stock, Quantity] = {acid: 0 * U}
