"""Optional smooth muscle context using the l09_pp1 release cohort.

O14974 GO:0017020 (IBA), doi:10.1152/physrev.00023.2003. Select
the unresolved SPI input as PP1 beta/delta equivalents in this scenario.
Assume each MYPT1 has available small partner and acts on one myosin
II regulatory site at a time. Distinguish cardiac MYL2 calcium sites.
Only unbound released PP1 remains available to the l01_hri reset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_pp1 import released
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MyosinTargeting(Component):
    source = (
        "Borrow l07_shoc2 binding scale (1 T at unit input, 2 T residence). "
        "Assume 1/T catalysis at unit assembled enzyme, stable subunits, "
        "and one phosphate released per reporter site. Water implicit."
    )
    regulator: Stock = reads_amount(U)
    catalytic: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=binding * regulator * catalytic,
                 per_cycle=[spend(1, regulator), spend(1, catalytic), form(1, active)])
    dissociate = cycle(rate=off * active,
                       per_cycle=[spend(1, active), form(1, regulator), form(1, catalytic)])
    reset = cycle(rate=activity * active * modified,
                  per_cycle=[move(1, modified, plain), form(1, pi)], publish_extent=True)


regulator = cell.stock(cytosol, "mypt1_sets", U)
active = cell.stock(cytosol, "mypt1_pp1", U)
modified = cell.stock(cytosol, "smooth_rlc_p", U)
plain = cell.stock(cytosol, "smooth_rlc", U)
route = MyosinTargeting(regulator=regulator, catalytic=released, active=active,
                        modified=modified, plain=plain, pi=phosphate_c)
parts: tuple[Component, ...] = (route,)
# One unit reporter, optional targeting cohort.
start: dict[Stock, Quantity] = {regulator: 0 * U, active: 0 * U, modified: 1 * U, plain: 0 * U}
