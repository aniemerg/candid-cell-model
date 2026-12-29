"""Limit ARL1 effector recruitment through the common ARFGAP1 cohort.
At equal preloaded ARL1 compare PHETA return, BIG1 activity and p24
delivery. Count held in both protein balances and one phosphate per
GDP-bound ARL1 produced. No reload within the pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_arfrp1 import local
from runs.contributions.l11_p24 import gap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ArlOneReset(Component):
    source = (
        "P40616 PMID 33715220 human ARL1-GTP regulation by ARFGAP1. "
        "Assume only unoccupied TGN ARL1 accessible, one GAP per "
        "encounter and immediate departure on hydrolysis. Borrow "
        "AP2-ARF6 unit capture and 2 T escape, assume 1 T catalytic "
        "step with buffered water. Keep the ARL1-bound GDP, no "
        "free GDP production. No conversion from hepatocyte hours to T."
    )
    switch: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=binding * switch * enzyme, per_cycle=[move(1, switch, held), spend(1, enzyme)])
    leave = cycle(rate=escape * held, per_cycle=[move(1, held, switch), form(1, enzyme)])
    reset = cycle(rate=turnover * held, per_cycle=[move(1, held, inactive), form(1, enzyme), form(1, pi)],
                  publish_extent=True)


held = cell.stock(cytosol, "tgn_arl1_gtp_arfgap1", U)
inactive = cell.stock(cytosol, "arl1_gdp", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("arl1_gap_escape_or_reset"),
    ArlOneReset(switch=local, enzyme=gap, held=held, inactive=inactive, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {held: 0 * U, inactive: 0 * U}
