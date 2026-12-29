"""TBC1D16 limits the exchangeable Rab4A-GTP available to RABEP2.

Compare RABEP2-dependent receptor return and KIF3 availability. Count
GTP with free and effector-bound active Rab4A, GDP with the inactive
form. Each reset releases phosphate without releasing GDP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_rab4a import rab
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RecyclingReset(Component):
    source = (
        "R-HSA-8854604 PMID 23019362 Rab4A GAP assays and early "
        "endosomal localization. Select the membrane-associated fraction. "
        "Assume effector binding protects Rab4A and the unoccupied pool "
        "mixes rapidly. Borrow Rab3GAP saturation form, 1 U midpoint "
        "and 1/T maximum. Assume buffered GEF, 0.5/T exchange at 1 U "
        "GTP and negligible reverse exchange. Water and H+ buffered."
    )
    enzyme: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    exchange = parameter(0.5 / (U * T), nonnegative=True)
    reset = cycle(rate=activity * enzyme * active / (active + half),
                  per_cycle=[move(1, active, resting), form(1, pi)], publish_extent=True)
    load = cycle(rate=exchange * resting * donor,
                 per_cycle=[move(1, resting, active), move(1, donor, displaced)], publish_extent=True)


active = cell.stock(cytosol, "endosomal_active_tbc1d16", U)
resting = cell.stock(cytosol, "rab4a_gdp", U)
parts: tuple[Component, ...] = (
    RecyclingReset(enzyme=active, active=rab, resting=resting, donor=gtp, displaced=gdp, pi=phosphate_c),
    synthesis(active, 0 * U / T, source="Optional endosomal TBC1D16 pulse."),
    degradation(active, 0.1 / T, source="Borrow EPI64 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, resting: 0 * U}
