"""One external noradrenaline cohort for NET and alpha1A recruitment.

P35348, PMID 37339967 human receptor structure with noradrenaline,
PMID 37563160 supports Gq coupling. Conditional coexpression with
NET on the same cell. Vary NET at fixed ligand and receptor, compare
PLC response and transporter uptake. Include binary and ternary in
noradrenaline and receptor balances. Ternary also holds one Gq-GDP.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l01_tacr3 import NeurokininBCapture
from runs.contributions.l08_net import external
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_mrgprx4 import resting, active
from runs.contributions.l10_cyclase import gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdrenergicCapture(NeurokininBCapture):
    source = (
        "Transfer TACR3 ordered encounter and 1 T release and unit "
        "exchange assumptions to alpha1A. Assume GDP stays until "
        "productive turnover and ligand stays bound across exchange. "
        "Borrow 2/T allocation limit for uptake versus capture."
    )


surface, bound, coupled = (cell.stock(cytosol, name, U) for name in
                           ("surface_adra1a", "na_adra1a", "na_adra1a_gnaq_gdp"))
parts: tuple[Component, ...] = (
    Access(pool=external).named("noradrenaline_access"),
    AdrenergicCapture(ligand=external, receptor=surface, bound=bound, ternary=coupled,
                      inactive=resting, engaged=active, donor=gtp, displaced=gdp),
)
start: dict[Stock, Quantity] = {surface: 0 * U, bound: 0 * U, coupled: 0 * U}
