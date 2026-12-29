"""Optional cisternal residence of the shared surface protein pulse.

Q9H8Y8 row 690079 (NAS). doi:10.1038/ncomms2669 reports accelerated
exocytic transport after GRASP depletion in HeLa cells. Borrow direction
only. A GRASP55 contribution at fixed GRASP65 is hypothetical. No
specific receptor interaction, cisterna count or glycan yield inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l11_copii import golgi
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CisternalResidence(Component):
    source = (
        "Treat trans association between two prelocalized scaffold units as "
        "one reversible bridge. Cargo in organized cisternae spends time "
        "away from budding regions. Rapid redistribution after bridge loss "
        "is approximated by a constant escape hazard. No coat synthesis."
    )
    mobile: Stock = reads_amount(U)
    bridges: Stock = reads_amount(U)
    accessible: Stock = reads_amount(U)
    interior: Stock = reads_amount(U)
    # At unit total, 0.5 U mobile and 0.25 U paired solve the synthetic
    # association balance. Then interior entry matches direct export at
    # 0.5/T before the common Golgi allocation. Mean residence is one T.
    pair = parameter(1 / (U * T), nonnegative=True)
    split = parameter(1 / T, nonnegative=True)
    retain = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    organize = cycle(rate=pair * mobile * mobile, per_cycle=[spend(2, mobile), form(1, bridges)])
    separate = cycle(rate=split * bridges, per_cycle=[spend(1, bridges), form(2, mobile)])
    enter = flow(source=accessible, target=interior, rate=retain * bridges * accessible,
                 publish_total=True)
    return_to_rim = flow(source=interior, target=accessible, rate=escape * interior)


mobile = cell.stock(cytosol, "cisternal_gorasp2", U)
bridges = cell.stock(cytosol, "gorasp2_bridges", U)
interior = cell.stock(cytosol, "cisternal_surface_cargo", U)
residence = CisternalResidence(mobile=mobile, bridges=bridges, accessible=golgi, interior=interior)
parts: tuple[Component, ...] = (residence,)
# Short closed redistribution. Add 1 U mobile alongside a Golgi pulse.
# Include interior in cargo balance and two scaffold units per bridge.
start: dict[Stock, Quantity] = {mobile: 0 * U, bridges: 0 * U, interior: 0 * U}
