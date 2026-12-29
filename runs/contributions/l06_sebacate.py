"""Compare sebacate, suberate and adipate at the same imported
dodecanedioyl-CoA. Release at C10 leaves only one acetyl-CoA,
one peroxide and one NADH from shortening. Account for the CoA
recovered in hydrolysis. No automatic cytosolic access.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_dca12 import DiacidHydrolysis, c10, stock
from runs.contributions.l06_acot8 import active, coa


class SebacateRelease(DiacidHydrolysis):
    source = (
        "MAR06810 RHEA:40592, PMID 16141203 ACOT8 activity on "
        "dicarboxylate esters. Borrow C8 and C12 1/(U T) dilute "
        "activity and CoASH inhibition at 1 U with buffered H+ and water."
    )


acid = stock("sebacate")
parts: tuple[Component, ...] = (
    SebacateRelease(enzyme=active, substrate=c10, acid=acid, coa=coa),
)
start: dict[Stock, Quantity] = {acid: 0 * U}
