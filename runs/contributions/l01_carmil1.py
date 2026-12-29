"""PMID 19846667. Human migrating cells show CARMIL1 association
with TRIO and dependence of Rac1 activation on CARMIL1. Test local
recruitment as the mechanism with no required direct contact.
At fixed TRIO vary available cortical CARMIL1 and compare WAVE2
capture across LAR inputs. Count one TRIO per occupied scaffold.
Each exchange returns one GDP and retains GTP on RAC1.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_trio_lar import enzyme, inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamellipodialTrio(SkaPairing):
    source = (
        "Assume one accessible CARMIL1 per GEF, 1/(U T) capture "
        "and 2 T residence. Only mobile TRIO reaches the existing "
        "rapid LAR recruitment route or undergoes basal turnover."
    )


class CorticalRacExchange(Component):
    source = (
        "Borrow l12_trio_lar GEF-D1 activity of 1/(U^2 T) on "
        "full localization. Omit independent effects on capping."
    )
    complex_pool: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    exchange = cycle(rate=activity * complex_pool * resting * donor,
                     per_cycle=[move(1, resting, active), move(1, donor, released)],
                     publish_extent=True)


scaffold = cell.stock(cytosol, "lamellipodial_carmil1", U)
pair = cell.stock(cytosol, "carmil1_trio", U)
parts: tuple[Component, ...] = (
    LamellipodialTrio(first=scaffold, second=enzyme, pair=pair),
    Access(pool=enzyme).named("trio_free_access"),
    # The TRIO scaffold and the CapZ CPI contacts of l02b_carmil1_capz now
    # both spend lamellipodial_carmil1. One policy, here with its owner.
    Access(pool=scaffold).named("lamellipodial_carmil1_access"),
    CorticalRacExchange(complex_pool=pair, resting=inactive, active=rac, donor=gtp, released=gdp),
)
start: dict[Stock, Quantity] = {scaffold: 0 * U, pair: 0 * U}
