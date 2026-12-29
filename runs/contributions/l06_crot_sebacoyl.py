"""Human-GEM 2.2.0 MAR06809 (CC BY 4.0).
Compare ACOT8 sebacate release and suberoyl formation after
one C12 diacid turn while varying free carnitine. Store one
C10 diacid per carnitine, freeing one CoA. Return requires CoA
and restores the original C10 donor for both consumers.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_crot_adipoyl import AdipoylTransfer, AdipoylReturn, active, carnitine, coa
from runs.contributions.l06_dca12 import c10, stock


class SebacoylTransfer(AdipoylTransfer):
    source = (
        "MAR06809 Q9UKG9 model assignment. Use C10 diacid as "
        "donor, borrowing C6DC and C12DC 1/(U² T) in each direction "
        "in the dilute regime. Retain l10_crot turnover assumption."
    )


class SebacoylReturn(AdipoylReturn):
    source = SebacoylTransfer.source


ester = stock("sebacoylcarnitine")
parts: tuple[Component, ...] = (
    SebacoylTransfer(enzyme=active, octanoyl=c10, carnitine=carnitine, ester=ester, coa=coa),
    SebacoylReturn(enzyme=active, stored=ester, free=coa, carnitine=carnitine, chain=c10),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
