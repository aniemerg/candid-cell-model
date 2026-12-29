"""A JADE2 scaffold competes with BRPF1 for MEAF6, ING5 and KAT7.

Q9HAF1, PMIDs 16387653 and 24065767 support HBO1 partner sets
and scaffold-dependent H4 versus H3 choice. Select JADE2 with
the K12 readout already assigned in l07_h4. Assume paired capture
of ING5 and MEAF6 by one free JADE2 before KAT7 commitment. This
order and exclusion of JADE2 ligase activity during assembly are
assumptions. Completed writers retain existing JADE2 exchange,
turnover and donor demand. No catalytic effect assigned to free MEAF6.

For added JADE2 and KAT7 inputs vary MEAF6 at fixed ING5 and BRPF1.
Follow new H4K12 and H3K14 acetylation, TIP60 assembly and free JADE2
for LSD1 tagging. Count one JADE2, ING5 and MEAF6 in each scaffold,
one additional KAT7 per writer. Released writer remainder retains all
but JADE2. With added free JADE2 the original free-versus-remainder
equality must include the input, intermediate and intact turnover.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_meaf6 import meaf6, TipAssembly
from runs.contributions.l07_brpf1 import ing5, kat7
from runs.contributions.l07_nurd_bridge import NuRDBridge
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l09_jade2 import jade2, hbo1
from runs.nuclear_inventory import cell, nucleus


class JadeScaffold(NuRDBridge):
    source = "Assume 1/(U² T) joint recruitment and 2 T mean residence as in NuRD bridge assembly."


scaffold = cell.stock(nucleus, "jade2_ing5_meaf6", U)
start: dict[Stock, Quantity] = {scaffold: 0 * U}
parts: tuple[Component, ...] = (
    JadeScaffold(available=jade2, mbd=ing5, gatad=meaf6, bound=scaffold),
    TipAssembly(subunit=kat7, partners=scaffold, channel=hbo1).named("jade2_hbo1_commit"),
    RemodelerAccess(pool=jade2).named("jade2_scaffold_access"),
    RemodelerAccess(pool=scaffold).named("jade2_intermediate_access"),
)
