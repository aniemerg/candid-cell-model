"""Q9GZU8. PMID 29934401 supports direct PIP30 binding to PA28γ
and increased association with nuclear proteasomes. Model stabilization
of the assembled cap, with unchanged p21 processing as a null estimate
for client selectivity. FAM192A is the same protein used by l04_pre_star.
Compare SLU7 recruitment and p21 disposal. Count held and busy in
PIP30, cap and core totals and busy in p21 totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l04_pre_star import free
from runs.contributions.l09_psme3 import capped, client, products, exchange
from runs.contributions.l09_turnover import Access, Process
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.nuclear_inventory import cell, nucleus


class CapRetention(InhibitorBinding):
    source = (
        "Assume one available PIP30 per capped core, already carrying "
        "the CK2 phosphates of l09_pip30_ck2. Match PA28γ 1 T unit encounter and 2 T "
        "residence. Require PIP30 release before cap dissociation."
    )


class RetainedCapture(Component):
    source = "Keep l09_psme3 free-p21 encounter rate of 0.5/(U T)."
    held: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    busy: Stock = reads_amount(U)
    capture = cycle(rate=exchange.encounter * held * client,
                    per_cycle=[spend(1, held), spend(1, client), form(1, busy)],
                    publish_extent=True)


held = cell.stock(nucleus, "pip30_psme3_core", U)
busy = cell.stock(nucleus, "pip30_psme3_core_p21", U)
parts: tuple[Component, ...] = (
    CapRetention(inhibitor=free, partner=capped, bound=held),
    Access(pool=free).named("pip30_access"),
    Access(pool=held).named("pip30_core_access"),
    RetainedCapture(held=held, client=client, busy=busy),
    Process(bound=busy, free=held, products=products).named("pip30_process_p21"),
)
start: dict[Stock, Quantity] = {held: 0 * U, busy: 0 * U}
