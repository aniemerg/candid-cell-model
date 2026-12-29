"""Compare thymidine restoration after matched TYMP cleavage at
low and high free guanine. Deoxyguanosine competes with HPRT1 for
base during synthesis and returns it upon phosphorolysis. Track
guanine, deoxyribose and phosphate separately across both extents.
"""

from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_pnp import GuanosineExchange, active
from runs.contributions.l06_queuine import guanine
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_tymp import sugar
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class DeoxyguanosineExchange(GuanosineExchange):
    source = (
        "P00491 RHEA:27741, MAR04603. Borrow l01_pnp dilute "
        "guanosine coefficients 1 and 2 per U² per T for cleavage "
        "and synthesis respectively, assuming no ribose discrimination "
        "in the low-occupancy regime. Use the existing PNP sites."
    )


dg = cell.stock(cytosol, "deoxyguanosine", U)
route = DeoxyguanosineExchange(enzyme=active, nucleoside=dg, pi=phosphate_c, base=guanine, ribose=sugar)
parts: tuple[Component, ...] = (route, Access(pool=sugar).named("deoxyribose_1p_access"))
start: dict[Stock, Quantity] = {dg: 0 * U}
