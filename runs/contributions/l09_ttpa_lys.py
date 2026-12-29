"""R-HSA-8874705. doi:10.1111/tra.12231 summarizes rat hepatocyte
and hepatoma localization evidence. Extrapolate a conditional
lysosome-facing TTPA fraction to the human hepatic pulse. Supply
alpha-tocopherol already exposed at the limiting membrane. Exclude
lumenal particles. After extraction share the mobile carrier,
recycling-endosome exchange and PIP2-mediated release of l11_ttpa.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l11_ttpa import LoadVitamin, free, loaded
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LysosomalPickup(LoadVitamin):
    source = "Borrow recycling-endosome 1/(U T) contact and 0.5/T escape for one accessible vitamin."


class TocopherolDeparture(Component):
    source = "Assume one T mean membrane departure as for surface release. Track a single forward pulse."
    bound: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    departure = parameter(1 / T, nonnegative=True)
    extract = flow(source=bound, target=mobile, rate=departure * bound, publish_total=True)


vitamin = cell.stock(lysosome, "membrane_alpha_tocopherol", U)
bound = cell.stock(cytosol, "lysosome_bound_ttpa_vitamin", U)
parts: tuple[Component, ...] = (
    LysosomalPickup(first=free, second=vitamin, pair=bound),
    Access(pool=bound).named("lysosomal_ttpa_access"),
    TocopherolDeparture(bound=bound, mobile=loaded),
)
# Add bound to both carrier and vitamin, vitamin to the latter only.
start: dict[Stock, Quantity] = {vitamin: 0 * U, bound: 0 * U}
