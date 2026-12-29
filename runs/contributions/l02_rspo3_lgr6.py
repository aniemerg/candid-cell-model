"""Q9BXY4. Track LGR6-dependent ligase capture alongside HSPGs.
Use existing RSPO3 and the same LGR6 sites as RSPO2. Resolve no
direct interaction between RSPO3 and Frizzled. Wnt availability can
respond through RNF43 tagging and through competition for LGR6.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l03_lgr6 import free
from runs.contributions.l06_rspo3 import SpondinWithdrawal, outside
from runs.contributions.l09_rnf43 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LgrSixWithdrawal(SpondinWithdrawal):
    source = (
        "R-HSA-8877884, Q9BXY4, eLife 54469. Transfer LGR-family "
        "bridging to one LGR6, RSPO3 and RNF43 per functional unit. "
        "Assume HSPG branch capture, dissociation and uptake rates. "
        "Retain internal partners over the short pulse."
    )


captured = cell.stock(cytosol, "surface_rspo3_lgr6_rnf43", U)
internal = cell.stock(cytosol, "internal_rspo3_lgr6_rnf43", U)
parts: tuple[Component, ...] = (
    Access(pool=outside).named("external_rspo3_access"),
    Access(pool=free).named("surface_lgr6_access"),
    Access(pool=captured).named("rspo3_lgr6_access"),
    LgrSixWithdrawal(ligand=outside, site=free, ligase=active, captured=captured, internal=internal),
)
# At matched WNT3A and RSPO2 vary RSPO3. Count captured and internal
# once in all three partner totals. Compare free ligase and LRP6 arrival.
start: dict[Stock, Quantity] = {captured: 0 * U, internal: 0 * U}
