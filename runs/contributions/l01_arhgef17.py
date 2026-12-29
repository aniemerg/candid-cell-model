"""Vary ACTG1 maturation by NAA80 at equal TEM4 and membrane RhoA.
Follow RhoA-GTP and Dia1-dependent ACTB incorporation. Keep gamma
and beta filaments distinct. Existing GAPs retain reset ownership.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_arhgap18 import membrane, signal
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l12_actg1 import young, aged
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrackExchange(Component):
    source = (
        "PMID 12071859 RhoA GEF. PMC3404065 isolated TEM4 actin-binding "
        "domain shows about 90-fold ATP-F-actin preference. Transfer "
        "that ratio to full-length TEM4 on ACTG1 as a sensitivity case. "
        "Rapid dilute binding, 1 U ATP-filament midpoint. Only localized "
        "enzyme acts. Assume 1/(U² T) exchange as in l02_arhgap18. "
        "Hepatocyte total copies do not calibrate active GEF."
    )
    enzyme: Stock = reads_amount(U)
    fresh: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    switched: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / (U * U * T), nonnegative=True)
    _weight = fresh + mature / 90
    _local = enzyme * _weight / (1 * U + _weight)
    exchange = cycle(rate=turnover * _local * resting * donor,
                     per_cycle=[move(1, resting, switched), move(1, donor, released)],
                     publish_extent=True)


enzyme = cell.stock(cytosol, "available_arhgef17", U)
parts: tuple[Component, ...] = (
    TrackExchange(enzyme=enzyme, fresh=young, mature=aged, resting=membrane, switched=signal,
                  donor=gtp, released=gdp),
    synthesis(enzyme, 0 * U / T, source="Optional cortical TEM4 cohort."),
    degradation(enzyme, 0.05 / T, source="Assume 20 T mean active lifetime."),
)
start: dict[Stock, Quantity] = {enzyme: 0 * U}
