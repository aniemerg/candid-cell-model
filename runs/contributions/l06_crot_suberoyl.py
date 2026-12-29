"""Human-GEM 2.2.0 MAR06832 (CC BY 4.0).
Interpret suberyl-CoA as the suberoyl product of sebacoyl
shortening. Compare adipoyl-CoA and free suberate with varied
carnitine at fixed C10 diacid input. Keep this C8 dicarboxylate
separate from octanoylcarnitine. Each forward transfer releases
one CoA. Each reverse transfer recovers one free carnitine.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_crot_adipoyl import AdipoylTransfer, AdipoylReturn, active, carnitine, coa
from runs.contributions.l06_dca12 import c8, stock


class SuberoylTransfer(AdipoylTransfer):
    source = (
        "MAR06832 Q9UKG9 model assignment. Apply C6DC and C10DC "
        "dilute CROT coefficients symmetrically to C8DC, 1/(U² T) "
        "without assuming net transfer under physiological conditions."
    )


class SuberoylReturn(AdipoylReturn):
    source = SuberoylTransfer.source


ester = stock("suberoylcarnitine")
parts: tuple[Component, ...] = (
    SuberoylTransfer(enzyme=active, octanoyl=c8, carnitine=carnitine, ester=ester, coa=coa),
    SuberoylReturn(enzyme=active, stored=ester, free=coa, carnitine=carnitine, chain=c8),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
