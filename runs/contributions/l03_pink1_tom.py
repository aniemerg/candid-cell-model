"""Reactome R-HSA-5205661. PMID 40080546, human cryo-EM at 3.1 Å,
places PINK1 in TOM40 and contacts TOM5/TOM20 in a depolarized array.
Count one accessible entry site per protomer. Transfer the channel
identity to energized import by analogy, without assuming the stable
dimer forms there. PMID 21115803 supports potential-dependent transit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_pink1 import incoming
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PinkRecruitment(Component):
    source = (
        "Supply a pulse of newly synthesized PINK1. One entry site "
        "represents one TOM core accessible to this cargo. Hold sites "
        "fixed over the pulse. Match TIMM23 unit-input capture at 1/T. "
        "Pool TIM engagement and transfer to the cleavage compartment "
        "with a 1 T residence for polarized membranes."
    )
    cargo: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * cargo * free,
                 per_cycle=[spend(1, cargo), spend(1, free), form(1, occupied)])
    enter = cycle(rate=transit * occupied,
                  per_cycle=[spend(1, occupied), form(1, free), form(1, imported)],
                  publish_extent=True)


cargo = cell.stock(cytosol, "full_length_pink1", U)
free = cell.stock(cytosol, "available_tom_entry_sites", U)
occupied = cell.stock(cytosol, "tom_bound_pink1", U)
route = PinkRecruitment(cargo=cargo, free=free, occupied=occupied, imported=incoming)
parts: tuple[Component, ...] = (route,)
# At unit PINK1 compare half and full TOM capacity. Free + occupied
# counts entry sites in this polarized pulse. Delivered amount equals
# remaining inner-membrane input plus presequence released by MPP.
start: dict[Stock, Quantity] = {cargo: 0 * U, free: 1 * U, occupied: 0 * U}
