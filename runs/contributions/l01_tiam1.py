"""Vary surface PIP2 and PIP3 at matched TIAM1 and GDP-Rac1.
Follow PAK3 activation and PLC substrate availability. Count one
intact lipid per bound GEF and retain GTP on Rac1 until existing
l12_kalrn hydrolysis. No second reset or extra membrane Rac supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l05_bdkrb2 import pip2
from runs.contributions.l06_tek import pip3
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l11_armus import rac
from runs.contributions.l12_kalrn import inactive
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TiamRecruitment(Component):
    source = (
        "Q13009, PMC1133961, cell localization and Rac exchange assays. "
        "PIP2 supports membrane recruitment, PIP3 stimulates exchange. "
        "Assume mutually exclusive occupancy, equal 1 T capture at unit "
        "lipid, 2 T residence and protection from turnover. Borrow "
        "Kalirin unit exchange for PIP3 and assume half that for PIP2. "
        "Use 2/T allocation for competing encounters and free retirement."
    )
    free: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    basal: Stock = reads_amount(U)
    enhanced: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(free, capacity=limit * free, grant=proportional)
    allocation = share(resting, capacity=limit * resting, grant=proportional)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    relative = parameter(0.5, nonnegative=True)
    dock2 = cycle(rate=bind * free * two, per_cycle=[move(1, free, basal), spend(1, two)])
    dock3 = cycle(rate=bind * free * three, per_cycle=[move(1, free, enhanced), spend(1, three)])
    leave2 = cycle(rate=off * basal, per_cycle=[move(1, basal, free), form(1, two)])
    leave3 = cycle(rate=off * enhanced, per_cycle=[move(1, enhanced, free), form(1, three)])
    load = cycle(rate=activity * (relative * basal + enhanced) * resting * donor,
                 per_cycle=[move(1, resting, active), move(1, donor, released)], publish_extent=True)


free = cell.stock(cytosol, "available_tiam1", U)
basal = cell.stock(cytosol, "pip2_tiam1", U)
enhanced = cell.stock(cytosol, "pip3_tiam1", U)
parts: tuple[Component, ...] = (
    TiamRecruitment(free=free, two=pip2, three=pip3, basal=basal, enhanced=enhanced,
                    resting=inactive, active=rac, donor=gtp, released=gdp),
    # The PIP2-docked cohort gained a second consumer: l01b_pard3_tiam1
    # captures it into a PAR3 complex that cannot load Rac1. The ceiling is
    # declared once here in the owner's file so release and that capture
    # share the pool.
    Access(pool=basal).named("pip2_tiam1_access"),
    synthesis(free, 0 * U / T, source="Optional TIAM1 supply."),
    degradation(free, 0.1 / T, source="Borrow Kalirin 10 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, basal, enhanced)}
