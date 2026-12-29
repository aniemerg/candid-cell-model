"""P02100. PMID 11159543 characterizes oxygen affinity and
cooperativity of human Gower-1. Use intact zeta2 epsilon2 tetramers
with four heme b from l03_gower. Restrict dissociation into dimers
to the unloaded form for this pulse. Ignore proton and BPG changes.

Compare EGLN2 oxygen access across HBE1 translation pulses with
matched zeta and heme. One molecule of O2 enters or leaves at
each step. Count free oxygen plus the occupancy-weighted sum and
oxygen consumed elsewhere. Each occupied tetramer still holds two
epsilon, two zeta and four heme. No direct oxygen chemistry here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gower import tetramer
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GowerOxygen(Component):
    source = (
        "Adair approximation with equal macroscopic step constants. "
        "Weights 1,x,x²,x³,x⁴ at x = O2/midpoint give Hill slope 2 "
        "at half occupancy, near the 1.9 reference (Ascenzi, Lincei "
        "2022, O2 affinity of human Hbs table). Choose initial 1 U O2 "
        "as midpoint without converting pressure to amount. Assume "
        "1 T release per step, competitive with tetramer assembly."
    )
    gas: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    three: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    midpoint = parameter(1 * U, within=(0.001, 1000))
    off = parameter(1 / T, nonnegative=True)
    _on = off * gas / midpoint
    load_one = cycle(rate=_on * empty,
        per_cycle=[move(1, empty, one), spend(1, gas)], publish_extent=True)
    unload_one = cycle(rate=off * one,
        per_cycle=[move(1, one, empty), form(1, gas)], publish_extent=True)
    load_two = cycle(rate=_on * one,
        per_cycle=[move(1, one, two), spend(1, gas)], publish_extent=True)
    unload_two = cycle(rate=off * two,
        per_cycle=[move(1, two, one), form(1, gas)], publish_extent=True)
    load_three = cycle(rate=_on * two,
        per_cycle=[move(1, two, three), spend(1, gas)], publish_extent=True)
    unload_three = cycle(rate=off * three,
        per_cycle=[move(1, three, two), form(1, gas)], publish_extent=True)
    load_full = cycle(rate=_on * three,
        per_cycle=[move(1, three, full), spend(1, gas)], publish_extent=True)
    unload_full = cycle(rate=off * full,
        per_cycle=[move(1, full, three), form(1, gas)], publish_extent=True)


one, two, three, full = states = tuple(
    cell.stock(cytosol, f"gower1_tetramer_{n}_oxygen", U) for n in range(1, 5)
)
parts: tuple[Component, ...] = (
    GowerOxygen(gas=oxygen, empty=tetramer, one=one, two=two, three=three, full=full),
    Access(pool=tetramer).named("unloaded_gower1_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
