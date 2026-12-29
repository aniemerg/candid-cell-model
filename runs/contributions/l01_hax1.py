"""Resolve HAX1 occupancy before Kv3.3-dependent Arp2/3 capture.

O00165, PMID 26997484. Supply unoccupied open Kv3.3 tetramers in
place of preloaded l08_kcnc3.opened. Compare local ACTB, potassium
efflux and free Arp2/3 as HAX1 varies. Count one HAX1 in all three
parent channel states including the inactive complex. Only the two
new channel states lack HAX1. Binding changes neither channel count
nor instantaneous permeability. Include both K efflux flows.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l08_kcnc3 import opened, route, potassium_in, potassium_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChannelRecruitment(Component):
    source = (
        "Assume 1 T unit encounter and 2 T residence. Release only "
        "before Arp2/3 capture and inactivation. Borrow initial "
        "inactivation and K rates. Assume protection by local actin "
        "restricted to channels with the adapter. Hold protein totals "
        "fixed without mapping hepatocyte copies to channel occupancy."
    )
    adapter: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=bind * free * adapter,
                    per_cycle=[move(1, free, complexed), spend(1, adapter)])
    release = cycle(rate=off * complexed,
                    per_cycle=[move(1, complexed, free), form(1, adapter)])
    close = flow(source=free, target=inactive, rate=route.closure * free)
    exit_k = flow(source=inside, target=outside,
                  rate=route.permeability * free * inside, publish_total=True)


adapter, free, inactive = (cell.stock(cytosol, name, U) for name in
                           ("available_hax1", "unoccupied_kv33_open", "unoccupied_kv33_inactive"))
parts: tuple[Component, ...] = (
    Access(pool=free).named("unoccupied_kv33_access"),
    # Kv3.3 here and EB2 in l12b_hax1_eb2 both draw on free HAX1.
    Access(pool=adapter).named("available_hax1_access"),
    ChannelRecruitment(adapter=adapter, free=free, complexed=opened, inactive=inactive,
                       inside=potassium_in, outside=potassium_out),
)
start: dict[Stock, Quantity] = {adapter: 0 * U, free: 0 * U, inactive: 0 * U}
