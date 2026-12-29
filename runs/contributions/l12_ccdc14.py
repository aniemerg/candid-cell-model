"""PMIDs 24613305 and 26297806. CCDC14 reduces centrosomal CEP63
localization and centriole duplication in cultured human cells. Treat
satellite retention as a hypothesis for that direction, without a
direct CDK2 interaction. Extend to the CEP63-dependent parent route
during a conditional centriole amplification pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_cep152 import site
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatellitePartition(Component):
    source = (
        "One effective satellite retention site per CCDC14 unit. "
        "Count CEP63 in parent-site equivalents. Assume equal 1 T "
        "capture at unit satellite or parent supply and 2 T satellite "
        "residence. Commit localized CEP63 to one growth opportunity "
        "with subsequent reuse outside this pulse."
    )
    mobile: Stock = reads_amount(U)
    satellite: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    positioned: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(mobile, capacity=limit * mobile, grant=proportional)
    encounter = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    retain = cycle(rate=encounter * satellite * mobile,
                   per_cycle=[move(1, mobile, held), spend(1, satellite)])
    release = cycle(rate=escape * held, per_cycle=[move(1, held, mobile), form(1, satellite)])
    target = cycle(rate=encounter * vacant * mobile,
                   per_cycle=[move(1, vacant, positioned), spend(1, mobile)], publish_extent=True)


mobile = cell.stock(cytosol, "mobile_cep63_capacity", U)
satellite = cell.stock(cytosol, "satellite_ccdc14", U)
held = cell.stock(cytosol, "satellite_ccdc14_cep63", U)
vacant = cell.stock(cytosol, "parent_sites_before_cep63", U)
parts: tuple[Component, ...] = (
    SatellitePartition(mobile=mobile, satellite=satellite, held=held, vacant=vacant, positioned=site),
)
# Vary CCDC14 at fixed CEP63. Compare parental and deuterosome use of
# CEP152. Include occupied and completed parent sites in CEP63 totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in (mobile, satellite, held, vacant)}
