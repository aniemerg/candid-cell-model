"""UPB-P17081-Q9H3Q1. GTP-loaded TC10 (RHOQ) engages BORG4 (CDC42EP4)
through its CRIB domain and keeps it off septins.

PMID 10490598 (two-hybrid with TC10 as bait and binding assays):
Borg1, Borg2, Borg4 and Borg5 bind both TC10 and Cdc42 in a
GTP-dependent manner and need an intact CRIB domain. PMID 11584266:
Borg binding to septins is negatively regulated by active Cdc42,
shown for Borg3. doi:10.1038/ncomms10090 (mouse Bergmann glia):
CDC42EP4 on septins positions GLAST (EAAT1) for glutamate clearance.
Transfer of the Cdc42 exclusion to TC10 and to BORG4 is assumed, as
l01_rhoq_borg5 assumes for BORG5. PMIDs 10934474 and 11162552 were
not needed here.

Coded here: mobile surface TC10-GTP of l01_rhoq holds one free
glial CDC42EP4 of l12_cdc42ep4. A held BORG4 cannot capture a
SEPT2/6/7 rod, so fewer scaffolds anchor EAAT1 at the perisynaptic
boundary and more of a local glutamate pulse spills over, while the
held TC10 is absent from exocyst docking for GLUT4 and from GTP
hydrolysis until it leaves. Hepatocyte CDC42EP4 2.93e4 copies per
cell (PMID 35579278, EV2 Tab3 row 9005) is a whole-cell total in
another cell type and sets no U here. Nothing happens without a
TC10-GTP pulse and free CDC42EP4, both absent by default.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_rhoq import active
from runs.contributions.l12_cdc42ep1 import BorgFiveBinding
from runs.contributions.l12_cdc42ep4 import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TcTenBorgFour(BorgFiveBinding):
    source = (
        "PMID 10490598 GTP-dependent CRIB binding. Match the BORG5 "
        "scales of 1/(U T) capture and 2 T residence. Assume a held "
        "BORG4 is excluded from septins and that held TC10 keeps its "
        "GTP until release. No affinity measured."
    )


held = cell.stock(cytosol, "rhoq_gtp_cdc42ep4", U)
parts: tuple[Component, ...] = (
    TcTenBorgFour(switch=active, effector=free, bound=held).named("l02_rhoq_borg4_hold"),
)
# Held counts one TC10 with its GTP and one CDC42EP4.
start: dict[Stock, Quantity] = {held: 0 * U}
