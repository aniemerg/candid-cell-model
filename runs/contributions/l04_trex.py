"""Chaperone joined background RNAs to nuclear pores before translation.

R03 CPX-7281 Description (inferred, ECO:0005547) and mammalian GANP
interaction and depletion experiments (PMID 22307388) support intact
TREX-2 facilitating pore delivery. Track competent complex equivalents,
leaving the (0) subunit counts and centrin variant unresolved. Assume the
illustrative minor cohort uses this route and both methylation states bind
equally. The independent bulk carrier model still owns ACTB and ALDH2.

Assign one available complex per RNA until pore delivery and immediate
passage, pooling downstream export and return. At unit availability the
assumed capture and delivery delays of 0.5 T each preserve the prior mean
1 T transit without competition. The 2/T access ceiling models finite
cargo throughput. Changing the available cohort also changes the time
left for WMM to act on unbound RNA. No physical calibration is implied.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l04_minor_activation as minor, l04_wmm as wmm
from runs.nuclear_inventory import cell, nucleus


class TrexAccess(Component):
    source = "CPX-7281. Share a closed cohort of mobile complexes over the short interval."
    available: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=ceiling * available, grant=proportional)


class PoreDelivery(Component):
    source = "PMID 22307388. Treat GANP-assisted transit and reuse as consecutive steps."
    available: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    carried: Stock = reads_amount(U)
    exported: Stock = reads_amount(U)
    loading = parameter(2 / (U * T), nonnegative=True)
    transport = parameter(2 / T, nonnegative=True)
    bind = cycle(
        rate=loading * available * mature,
        per_cycle=[spend(1, available), spend(1, mature), form(1, carried)],
        publish_extent=True,
    )
    deliver = cycle(
        rate=transport * carried,
        per_cycle=[spend(1, carried), form(1, available), form(1, exported)],
        publish_extent=True,
    )


free = cell.stock(nucleus, "available_trex2", U)
plain_bound = cell.stock(nucleus, "trex2_minor_plain", U)
marked_bound = cell.stock(nucleus, "trex2_minor_m6a", U)
plain = PoreDelivery(
    available=free, mature=minor.joined, carried=plain_bound, exported=wmm.plain,
).named("trex2_plain")
marked = PoreDelivery(
    available=free, mature=wmm.tagged, carried=marked_bound, exported=wmm.marked,
).named("trex2_marked")
parts: tuple[Component, ...] = (TrexAccess(available=free), plain, marked)
start: dict[Stock, Quantity] = {free: 1 * U, plain_bound: 0 * U, marked_bound: 0 * U}
