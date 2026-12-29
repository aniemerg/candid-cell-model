"""Human-GEM 2.2.0 MAR05106. Vary free carnitine at matched C12
input and compare peroxide and acetyl-CoA yield from shortening.
C12DC sequestration releases CoA without producing free diacid.
CoA-driven reversal restores the same ACOX1 and ACOT8 substrate.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_crot_adipoyl import AdipoylTransfer, AdipoylReturn, active, carnitine, coa
from runs.contributions.l06_dca12 import c12, stock


class DodecanedioylTransfer(AdipoylTransfer):
    source = (
        "MAR05106 model assignment of Q9UKG9. Substitute dodecanedioyl "
        "for the acyl group in both directions. Assume low occupancy "
        "and borrow C6DC coefficients 1/(U² T) without human C12DC kinetics."
    )


class DodecanedioylReturn(AdipoylReturn):
    source = DodecanedioylTransfer.source


ester = stock("dodecanedioylcarnitine")
parts: tuple[Component, ...] = (
    DodecanedioylTransfer(enzyme=active, octanoyl=c12, carnitine=carnitine, ester=ester, coa=coa),
    DodecanedioylReturn(enzyme=active, stored=ester, free=coa, carnitine=carnitine, chain=c12),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
