"""Partition the EMILIN1 trimer between soluble and fibre-associated
presentation. At matched trimer vary ELN patches and follow MMP12
access and talin occupancy. Both added states retain one FBLN5 patch
and three EMILIN1 chains. Only the bridge holds a talin-integrin unit.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_emilin1 import EmilinContact, trimer, attached
from runs.contributions.l02_loxl1 import site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FibrePresentation(EmilinContact):
    source = (
        "R-HSA-2161282 PMC343785 EMILIN-1 binding to elastin and "
        "fibulin-5 in matrix studies. Assume one effective site per "
        "ELN:FBLN5 patch and persistent integrin accessibility on bound "
        "trimers. Borrow l01_emilin1 1/(U T) capture and 2 T residence. "
        "Require reverse-order release before LOXL1 or MMP12 access."
    )


presented = cell.stock(cytosol, "matrix_eln_fbln5_emilin1", U)
bridge = cell.stock(cytosol, "matrix_eln_fbln5_emilin1_integrin_talin", U)
parts: tuple[Component, ...] = (
    Access(pool=trimer).named("matrix_emilin1_access"),
    Access(pool=presented).named("fibre_emilin1_access"),
    FibrePresentation(receptor=site, trimer=trimer, bound=presented).named("emilin1_fibre"),
    FibrePresentation(receptor=attached, trimer=presented, bound=bridge).named("emilin1_fibre_bridge"),
)
start: dict[Stock, Quantity] = {presented: 0 * U, bridge: 0 * U}
