"""MAR04735 RHEA:26521. PMC5959979 proposes ACADSB, ECHS1
and HIBCH as a minor route from propionyl-CoA to 3-hydroxypropionate.
Rat liver isotope evidence motivates an illustrative branch only.
Stop at free C3 acid. Buffer water. Retain enzyme-bound FAD and
hand electrons to the same ETF pool as isoleucine oxidation.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l03_acads as ref
from runs.contributions.l03_hibch import HIBCHHydrolysis, active as hibch
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_propionyl import propionyl
from runs.contributions.l11_acadsb import active
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MinorC3Entry(ref.ETFReduction):
    source = "Assume dilute ACADSB capture at the C4 rate for an upper comparison."


class C3Hydration(Component):
    source = (
        "Use 1/T hydration at unit ECHS1 as for valine metabolism. "
        "Assume symmetric exchange before downstream thioester cleavage."
    )
    enzyme: Stock = reads_amount(U)
    dry: Stock = reads_amount(U)
    wet: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    hydrate = flow(source=dry, target=wet, rate=activity * enzyme * dry, publish_total=True)
    dehydrate = flow(source=wet, target=dry, rate=activity * enzyme * wet, publish_total=True)


class HydroxypropionylRelease(HIBCHHydrolysis):
    source = "Borrow the C4 ester turnover of HIBCH. Each hydrolysis returns one C3 acid and CoA."


dry = cell.stock(matrix, "acrylyl_coa", U)
wet = cell.stock(matrix, "3_hydroxypropionyl_coa", U)
acid = cell.stock(matrix, "3_hydroxypropionate", U)
parts: tuple[Component, ...] = (
    MinorC3Entry(active=active, donor=propionyl, enoyl=dry, oxidized=ref.oxidized,
                 radical=ref.radical),
    C3Hydration(enzyme=ref.echs1, dry=dry, wet=wet),
    Access(pool=wet).named("matrix_hydroxypropionyl_access"),
    HydroxypropionylRelease(enzyme=hibch, ester=wet, acid=acid, released=ref.coa),
)
# Each complete diversion from PCC reduces two ETF and frees one CoA.
start: dict[Stock, Quantity] = {dry: 0 * U, wet: 0 * U, acid: 0 * U}
