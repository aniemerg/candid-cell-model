"""CGN Q9P2M7, PMID 19538293. Transfer epithelial junction sequestration
to an optional human junction pulse. Compare DIAPH1 growth at equal total
GEF-H1 across free, CAPN6-held and CGN-held forms. In this comparison
exclude GEF-H1 from the generic RhoSwitch input. No hours-to-T mapping.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_arhgap18 import signal
from runs.contributions.l05_ggtase import membrane
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l12_capn6 import gef
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CingulinTrap(SkaPairing):
    source = ("One accessible junction site per held GEF. Assume stable sites "
              "and borrow SkaPairing unit encounter and 2 T residence.")


class GefH1Exchange(Component):
    source = __doc__
    free: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    # Same unit-input 1/T exchange scale as RhoSwitch.
    activity = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=activity * free * mobile * donor,
                     per_cycle=[move(1, mobile, loaded), move(1, donor, released)],
                     publish_extent=True)


site = cell.stock(cytosol, "junction_cgn_site", U)
held = cell.stock(cytosol, "junction_cgn_arhgef2", U)
parts: tuple[Component, ...] = (
    CingulinTrap(first=site, second=gef, pair=held),
    GefH1Exchange(free=gef, mobile=membrane, loaded=signal, donor=gtp, released=gdp),
)
start: dict[Stock, Quantity] = {site: 0 * U, held: 0 * U}
