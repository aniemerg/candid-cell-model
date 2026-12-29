"""Q9BYC5. Can Golgi donor competition shift polarized AAT export?

PMID 16899455 found reduced biliary alpha1-antitrypsin in mice
lacking Fut8. Test preferential apical sorting as one explanation,
without a specific lectin assignment. Select human SERPINA1 with
one accessible G0 site (FUT8 structure PMID 32080177); other sites
already processed. Terminal maturation lumped in export. No direct
mixing of bile and sinusoidal compartments or return to cytosol.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l02_fut6 import LewisXTransfer
from runs.contributions.l02_fut8 import fut8, lumen, gdp
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HepaticCoreTransfer(LewisXTransfer):
    source = "Match FUT8 unit activity on G0. One GDP-fucose per core with GDP in Golgi."


class HepaticSorting(Component):
    source = (
        "Assume 2 T mean exit like COPII surface delivery, with "
        "a trial doubling of apical fraction from 0.2 to 0.4 upon "
        "core modification. Neither fraction measured."
    )
    cargo: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    plasma: Stock = reads_amount(U)
    exit_rate = parameter(0.5 / T, nonnegative=True)
    apical = parameter(0.2, within=(0, 1))
    to_bile = flow(source=cargo, target=bile, rate=exit_rate * apical * cargo, publish_total=True)
    to_plasma = flow(source=cargo, target=plasma, rate=exit_rate * (1 - apical) * cargo)


bare, marked = (golgi_stock("serpina1_" + state) for state in ("g0", "g0f"))
parts: tuple[Component, ...] = (
    HepaticCoreTransfer(active=fut8, site=bare, product=marked, donor=lumen, released=gdp),
)
start: dict[Stock, Quantity] = {bare: 0 * U, marked: 0 * U}
for label, cargo, fraction in (("bare", bare, 0.2), ("core_fucosylated", marked, 0.4)):
    bile, plasma = (cell.stock(cytosol, side + "_serpina1_" + label, U) for side in ("bile", "plasma"))
    parts += (
        Access(pool=cargo).named("serpina1_" + label + "_access"),
        HepaticSorting(cargo=cargo, bile=bile, plasma=plasma, apical=fraction).named("sort_aat_" + label),
    )
    start.update({bile: 0 * U, plasma: 0 * U})
# Vary FUT6 substrate at fixed AAT input and compare bile delivery.
# Total chain count spans all six forms. Three marked forms track
# net transfer and cumulative GDP generated on this branch.
