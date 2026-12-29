"""Finite illustrative DAB2 supply, initially all cytosolic."""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PitRecruitment(Component):
    source = (
        "R03 DAB2 P98082 rows 355147 (TAS, cytosol), 355169 (IDA, "
        "clathrin-coated pit), 355108 (IMP, clathrin-cargo adaptor). "
        "Assume constitutive exchange with an implicit excess of pits. "
        "The recruited pool represents locally available adaptor across "
        "many pits, independent of turnover of any one vesicle. "
        "Exchange rates and the starting cohort are synthetic."
    )
    available: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    recruitment = parameter(0.5 / T, nonnegative=True)
    release = parameter(0.3 / T, nonnegative=True)
    bind = flow(source=available, target=recruited, rate=recruitment * available)
    unbind = flow(source=recruited, target=available, rate=release * recruited)


free = cell.stock(cytosol, "dab2_available", U)
pit = cell.stock(cytosol, "dab2_pit_associated", U)
exchange = PitRecruitment(available=free, recruited=pit)
parts: tuple[Component, ...] = (
    exchange,
    # Around a dozen cargo routes recruit this adaptor -- CUBAM in
    # l06_cubam and l08_cubam_apoa1, PRL in l12_prl and the rest --
    # and it had no allocation at all, so withdrawals were unbounded.
    # Its one policy belongs here with the declaration.
    Access(pool=pit).named("dab2_pit_associated_access"),
)
start: dict[Stock, Quantity] = {free: 1 * U, pit: 0 * U}
