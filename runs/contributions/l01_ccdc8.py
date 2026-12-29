"""Sequential CCDC8 priming before OBSL1 assembly.

Q9H0W5. PMC6763242 Figs. 3–4 support CK2 Ser146 priming before
GSK3 Ser142 transfer in human cells and dependence of OBSL1 binding
on both marks. Select the same untagged competent GSK3B pool as WNT1.
Use an already membrane-localized CCDC8 pulse with accessible sites.
Short interval before dephosphorylation.

Replace direct doubly marked input with bare CCDC8. Vary FBXO17
capture at matched CK2 and compare OBSL1 recruitment and LL5beta
tagging. Each primed chain retains one phosphate, site and subsequent
complexes two. Each transfer consumes one ATP and returns one ADP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_obsl1 import site
from runs.contributions.l06_cdh1_ck2 import CadherinTailTransfer, active
from runs.contributions.l09_fbxo17 import client
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CcdcEightMark(CadherinTailTransfer):
    source = (
        "Borrow CK2 turnover 1/T at unit kinase and saturating ATP, "
        "1 U ATP midpoint. Assume equal GSK3B transfer scale at low load."
    )


bare = cell.stock(cytosol, "membrane_ccdc8", U)
primed = cell.stock(cytosol, "ccdc8_ps146", U)
parts: tuple[Component, ...] = (
    CcdcEightMark(kinase=active, before=bare, after=primed, atp=atp_c, adp=adp_c).named("ccdc8_ck2"),
    CcdcEightMark(kinase=client, before=primed, after=site, atp=atp_c, adp=adp_c).named("ccdc8_gsk3b"),
)
start: dict[Stock, Quantity] = {bare: 0 * U, primed: 0 * U}
