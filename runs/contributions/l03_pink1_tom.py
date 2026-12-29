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
    vdac_pair: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    # Reactome R-HSA-5205672, PMID 20126261. Use a nonnegative
    # ratio of stalled to transit-competent opportunity. Zero means
    # polarized, high ratios approximate failure of inward transfer.
    damage = parameter(0, nonnegative=True)
    association = parameter(0.5 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    transit = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * cargo * free,
                 per_cycle=[spend(1, cargo), spend(1, free), form(1, occupied)])
    enter = cycle(rate=transit * occupied / (1 + damage),
                  per_cycle=[spend(1, occupied), form(1, free), form(1, imported)],
                  publish_extent=True)

    # PMID 40080546. Use a preformed VDAC2 dimer, two PINK1-occupied
    # TOM cores and a stable array during the pulse. At unit stocks
    # and high damage the two-site demand approaches 1 U/T.
    stabilize = cycle(
        rate=association * occupied * occupied * vdac_pair * damage / (1 + damage),
        per_cycle=[spend(2, occupied), spend(1, vdac_pair), form(1, dimer)],
        publish_extent=True,
    )


vdac_pair = cell.stock(cytosol, "available_outer_membrane_vdac2_dimers", U)
dimer = cell.stock(cytosol, "stalled_tom_vdac2_pink1_dimer", U)
cargo = cell.stock(cytosol, "full_length_pink1", U)
free = cell.stock(cytosol, "available_tom_entry_sites", U)
occupied = cell.stock(cytosol, "tom_bound_pink1", U)
route = PinkRecruitment(cargo=cargo, free=free, occupied=occupied, imported=incoming,
                        vdac_pair=vdac_pair, dimer=dimer)
parts: tuple[Component, ...] = (route,)
# At unit PINK1 compare half and full TOM capacity. Free + occupied
# counts entry sites in this polarized pulse. Delivered amount equals
# remaining inner-membrane input plus presequence released by MPP.
# Under damage add twice the array amount to both TOM and PINK1
# balances. Retention diverts PINK1 away from the MPP/PARL route.
start: dict[Stock, Quantity] = {vdac_pair: 0.5 * U, dimer: 0 * U, cargo: 0 * U, free: 1 * U, occupied: 0 * U}
