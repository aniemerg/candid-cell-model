"""Vary PTPRM-recovered p120 at fixed CDH1:JUP and CTNNA1.
Watch beta-catenin junction retention and nuclear Kaiso availability.
Count one p120, CDH1, JUP and CTNNA1 per assembled contact.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_p120 import P120Retention, p120
from runs.contributions.l06_cdh1_jup_alpha import occupied
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JupRetention(P120Retention):
    source = (
        "Reactome 99 R-HSA-9817325 PMIDs 9700170, 21937720, 20371349. "
        "Select prebound CTNNA1 with JUP as the alternative catenin. "
        "Assume reversible p120 recruitment after CTNNA1 capture, "
        "with reverse-order release and no extra contact stabilization "
        "after release. Borrow l01_p120 1/(U T) capture, 4 T residence "
        "and 2/T surface access. Existing Kaiso rule allocates p120."
    )


junction = cell.stock(cytosol, "surface_cdh1_jup_ctnna1_ctnnd1", U)
parts: tuple[Component, ...] = (
    Access(pool=occupied).named("cdh1_jup_ctnna1_access"),
    JupRetention(mobile=occupied, adaptor=p120, junction=junction),
)
start: dict[Stock, Quantity] = {junction: 0 * U}
