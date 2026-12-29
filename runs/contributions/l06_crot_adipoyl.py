"""Conditional C6 dicarboxylate branch of peroxisomal shortening.
Human-GEM 2.2.0 MAR04445, Metabolic Atlas MAM03499x. Compare
adipate available for export at fixed suberoyl input as local
carnitine varies. Both ACOT8 and forward CROT free one CoA, but
only CROT retains the C6 group for CoA-dependent recovery.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_adipoyl import adipoyl, peroxisome
from runs.contributions.l06_crot_c11 import CrotReturn
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_crot import PeroxisomalCarnitineTransfer, active, carnitine, coa
from runs.nuclear_inventory import cell


class AdipoylTransfer(PeroxisomalCarnitineTransfer):
    source = (
        "MAR04445 CROT assignment is a model assumption. Substitute "
        "adipoyl for the C8 donor. Borrow 1/(U² T) on each side as "
        "a neutral dilute estimate without a measured C6DC preference."
    )


class AdipoylReturn(CrotReturn):
    source = AdipoylTransfer.source


ester = cell.stock(peroxisome, "adipoylcarnitine", U)
parts: tuple[Component, ...] = (
    Access(pool=adipoyl).named("peroxisomal_adipoyl_access"),
    AdipoylTransfer(enzyme=active, octanoyl=adipoyl, carnitine=carnitine, ester=ester, coa=coa),
    AdipoylReturn(enzyme=active, stored=ester, free=coa, carnitine=carnitine, chain=adipoyl),
)
start: dict[Stock, Quantity] = {ester: 0 * U}
