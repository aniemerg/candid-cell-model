"""R-HSA-5577213. PMID 10762351 reports higher current density
with alpha2delta2 and alpha1C coexpression. Resolve the optional
beta2 variant by assembly alone. No inferred voltage shift or
calibration to cardiac expression. Compare shared bath depletion,
RyR2 recruitment and SERCA use across processed alpha2delta2 inputs
at the same beta2 opening condition and limiting alpha2delta1.

Count one processed pair, one pore and one beta2 through delivery.
Use cumulative opening for variant accounting after channels join
the common conducting and inactive pools.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount, spend
from runs.contributions.l01_cacnb2 import folded, assembly
from runs.contributions.l03_cav11 import pair
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cav12 import conducting
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlternativePair(Component):
    source = (
        "Borrow beta2/delta1 encounter 1/(U T), delivery 0.8/T and "
        "the same opening hazard (default 0/T) during a short pulse."
    )
    precursor: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * precursor * auxiliary,
                 per_cycle=[move(1, precursor, full), spend(1, auxiliary)])
    deliver = flow(source=full, target=surface, rate=assembly.transit * full)
    activate = flow(source=surface, target=opened, rate=assembly.opening * surface, publish_total=True)


assembled = cell.stock(cytosol, "intracellular_cav12_beta2_d2", U)
surface = cell.stock(cytosol, "closed_surface_cav12_beta2_d2", U)
parts: tuple[Component, ...] = (
    Access(pool=folded).named("cav12_beta2_precursor_access"),
    Access(pool=pair).named("cacna2d2_pair_access"),
    AlternativePair(precursor=folded, auxiliary=pair, full=assembled, surface=surface, opened=conducting),
)
start: dict[Stock, Quantity] = {assembled: 0 * U, surface: 0 * U}
