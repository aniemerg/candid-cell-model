"""Q9NXA8 RHEA:47672. Choose cytosolic SIRT5 for the glycolytic
comparison. PMC4571487 mouse liver malonylome and GAPDH K184
charge-mimic activity motivate conditional inhibition. Neither
human occupancy nor full inhibition is established by that assay.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount,
    share, spend,
)
from runs.contributions.l06_ldh4 import nad
from runs.contributions.l06_nnmt import nicotinamide
from runs.contributions.l10_gapdh import gapdh
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Demalonylation(Component):
    source = (
        "Assume one blocking malonyllysine per unavailable GAPDH "
        "activity unit with immediate recovery upon removal. Buffer "
        "water and protons. Use unit NAD half-response and nominal "
        "1/T processing per substrate at unit enzyme and high NAD."
    )
    enzyme: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    acyl: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    restore = cycle(
        rate=activity * enzyme * blocked * donor / (1 * U + donor),
        per_cycle=[move(1, blocked, active), spend(1, donor), form(1, released), form(1, acyl)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_sirt5", U)
blocked = cell.stock(cytosol, "malonyl_gapdh", U)
acyl = cell.stock(cytosol, "o_malonyl_adp_ribose", U)
route = Demalonylation(enzyme=active, blocked=blocked, active=gapdh, donor=nad,
                       released=nicotinamide, acyl=acyl)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Balance unit cytosolic SIRT5 supply."),
    degradation(active, 0.05 / T, source="Borrow active GAPDH lifetime of 20 T."),
    degradation(blocked, 0.05 / T, source="Assume equal loss for marked cohort with adduct."),
    SharedDraw(pool=blocked).named("cytosol_malonyl_gapdh_shared_draw"),
)
# Replace half of initial GAPDH by blocked. Compare SIRT5 activity
# at limiting NAD. Each recovery supplies one NNMT substrate but
# consumes one NAD otherwise available for triose oxidation.
start: dict[Stock, Quantity] = {active: 1 * U, blocked: 0 * U, acyl: 0 * U}
