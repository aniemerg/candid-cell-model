"""Q9NS91, PMID 21422291. Rad6/Rad18 transfers a single ubiquitin
onto PCNA. Use the UBE2B partner already tracked by l09_hltf. Supply
an optional eligible clamp pulse distinct from the postreplicative
rings in l01_atad5. No downstream outcome assigned to either mark.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_hltf import partner, ring
from runs.contributions.l09_ube2a import RAD6Charging, e1, ubiquitin, atp_c, amp, ppi
from runs.nuclear_inventory import cell, nucleus


class PairCharging(RAD6Charging):
    source = (
        "Assume UBA1 can charge RAD6B in the intact pair. Borrow "
        "RAD6A loading, spending one ATP and one free Ub per pair. "
        "A charged pair remains unavailable for HLTF until transfer."
    )


class ClampPriming(Component):
    source = (
        "Assume one available site per ring with the 1 T transfer "
        "scale of l09_hltf at unit charged pair. Return RAD18:UBE2B "
        "intact. Only free pair undergoes the existing first-order loss."
    )
    charged: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    clamp: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    transfer = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * charged * clamp,
                 per_cycle=[move(1, charged, discharged), move(1, clamp, marked)])


charged = cell.stock(nucleus, "rad18_ube2b_ub", U)
clamp = cell.stock(nucleus, "eligible_unmodified_pcna", U)
parts: tuple[Component, ...] = (
    PairCharging(e1=e1, free=partner, ub=ubiquitin, atp=atp_c, charged=charged, amp=amp, ppi=ppi),
    ClampPriming(charged=charged, discharged=partner, clamp=clamp, marked=ring),
)
start: dict[Stock, Quantity] = {charged: 0 * U, clamp: 0 * U}
