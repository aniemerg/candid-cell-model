"""P63098. PMC4783466 multilevel calcineurin activation, forms
I and II. Preserve PPP3R1 on PPP3CB throughout. Two tightly
held calcium ions remain in form I. Loading two lower-affinity
sites permits the existing l02_akap5 CaM recruitment step.
Keep the four CaM ions distinct. Ignore residual basal activity.

Compare NFAT and tau reset after equal Ca pulses. Replace some
preloaded resting units with low units and return two calcium
per replacement. Count two ions per low, four per resting and
eight per anchored or mobile enzyme. Include all in the original
closed AKAP5 cohort and retain its reset route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_akap5 import resting, calcium
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RegulatoryLoading(Component):
    source = (
        "Optional exchange with 1 U effective midpoint. Assume "
        "rapid second ion capture as in l02_akap5 CaM loading. "
        "Use exchange 1/T for comparison with CaM activation, "
        "zero to preserve the preloaded reference pulse. Protect "
        "lower-affinity ions during CaM occupancy."
    )
    ca: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    exchange = parameter(0 / T, nonnegative=True)
    load = cycle(rate=exchange * partial * ca / (1 * U),
                 per_cycle=[move(1, partial, ready), spend(2, ca)], publish_extent=True)
    unload = cycle(rate=exchange * ready, per_cycle=[move(1, ready, partial), form(2, ca)])


low = cell.stock(cytosol, "akap5_ppp3cb_ppp3r1_ca2", U)
route = RegulatoryLoading(ca=calcium, partial=low, ready=resting)
parts: tuple[Component, ...] = (route, Access(pool=resting).named("akap5_ppp3r1_access"))
start: dict[Stock, Quantity] = {low: 0 * U}
