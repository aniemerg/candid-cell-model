"""P15311. PMID 12808036 reports calcium-dependent dimeric S100P
binding to dormant ezrin and F-actin engagement in vitro. Assume a
responsive epithelial cohort. Keep the existing PIP2 route separate
and count this complex only as an actin contact, without membrane
tethering or additional phosphorylation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l01_ezrin import free
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CalciumOpening(Component):
    source = (
        "Assume one ezrin per S100P dimer, calcium in rapid equilibrium "
        "with negligible depletion and a 1 U midpoint. Use the PIP2 "
        "tether encounter and dissociation scales for both steps. The "
        "actin contact must break before refolding. Stable protein "
        "cohorts over this short calcium pulse."
    )
    ezrin: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    recruit = cycle(rate=association * ezrin * sensor * calcium / (1 * U + calcium),
                    per_cycle=[move(1, ezrin, opened), spend(1, sensor)])
    close = cycle(rate=off * opened, per_cycle=[move(1, opened, ezrin), form(1, sensor)])
    attach = cycle(rate=association * polymer * opened,
                   per_cycle=[move(1, opened, bound), spend(1, polymer)], publish_extent=True)
    detach = cycle(rate=off * bound, per_cycle=[move(1, bound, opened), form(1, polymer)])


sensor = cell.stock(cytosol, "mobile_s100p_dimer", U)
opened = cell.stock(cytosol, "s100p_open_ezrin", U)
bound = cell.stock(cytosol, "s100p_ezrin_actb", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("mobile_ezrin_access"),
    Access(pool=opened).named("s100p_ezrin_access"),
    CalciumOpening(ezrin=free, sensor=sensor, calcium=calcium, opened=opened,
                   polymer=filament, bound=bound),
)
# At equal total ezrin compare PIP2 docking and actin availability.
# Both complexes retain one dimer. Only bound retains one ACTB.
start: dict[Stock, Quantity] = {sensor: 0 * U, opened: 0 * U, bound: 0 * U}
