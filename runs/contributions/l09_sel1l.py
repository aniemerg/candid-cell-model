"""Q9UBV2. PMIDs 18264092 and 29706535 support alternative ER
lectin routes to SEL1L-HRD1. Restrict to the shared glycoprotein
cohort of l02_os9. Preserve its ordinary release route. Compare
OS9 retention and UBE2G2 discharge at matched lectin abundance
and variable DERL2. Free HRD1 already includes SEL1L. Hepatocyte
half-lives cannot set an independent loss for this subunit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_os9 import xtp3b, on_xtp3b
from runs.contributions.l09_derl2 import LectinPriming, active, derl2, aup1, charged, idle, stages
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class XtpRetention(LectinPriming):
    source = (
        "Assume XTP3B can remain engaged through DERL2 docking, "
        "like OS9. Borrow unit-input 1 T recruitment, 2 T escape "
        "and 1 T priming. One AUP1 and UBE2G2-bound ubiquitin "
        "enter at priming. XTP3B, DERL2 and free E2 return then."
    )


held = cell.stock(cytosol, "er_derl2_xtp3b_hrd1_sel1l_client", U)
# Count held in XTP3B, DERL2, HRD1-SEL1L and total ER client pools.
# Stage one retains only HRD1-SEL1L, AUP1 and the modified client.
parts: tuple[Component, ...] = (
    XtpRetention(client=on_xtp3b, lectin=xtp3b, ligase=active, channel=derl2, held=held,
                 adaptor=aup1, donor=charged, empty=idle, tagged=stages[1]),
    Access(pool=on_xtp3b).named("xtp3b_client_access"),
    Access(pool=held).named("xtp3b_sel1l_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
