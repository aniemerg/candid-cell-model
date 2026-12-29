"""Q9BVA0. PMIDs 10751153 and 26929214 support p80 association
with alternative catalytic chains. Select a fully decorated ring
as an accounting limit, assuming six p60:p80 pairs per active
hexamer. Replace an equal number of preassembled rings in the
katanin pulse. Compare gap repair and IFT74 substrate at varying
p80. Include six of each partner per ring through occupied sites
and joint retirement. No extra extraction chemistry or transfer
of liver total copies to the spindle population.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l01_katanin import active as a1
from runs.contributions.l01_katnal1 import active as al1
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class KataninPair(BAF45Binding):
    source = (
        "Assume 1:1 pairing with equal 1/(U T) encounters and "
        "0.5/T escape as for KATNAL1 docking. Omit KATNBL1."
    )


class RingCompletion(Component):
    source = (
        "Approximate cooperative recruitment by a first-order "
        "conversion of paired chain equivalents over 2 T. Treat "
        "activation and positioning as implicit. No mixed rings."
    )
    pair: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    rate = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=rate * pair / 6,
                     per_cycle=[spend(6, pair), form(1, ring)], publish_extent=True)


regulator, first, second, pair_a, pair_l = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "free_katnb1", "free_katna1", "free_katnal1", "katna1_katnb1", "katnal1_katnb1",
    )
)
parts: tuple[Component, ...] = (
    KataninPair(scaffold=regulator, partner=first, assembled=pair_a).named("katna1_pair"),
    KataninPair(scaffold=regulator, partner=second, assembled=pair_l).named("katnal1_pair"),
    RingCompletion(pair=pair_a, ring=a1).named("katna1_ring"),
    RingCompletion(pair=pair_l, ring=al1).named("katnal1_ring"),
    *(Access(pool=s).named(f"katnb1_access_{i}") for i, s in enumerate((regulator, pair_a, pair_l))),
    synthesis(regulator, 0 * U / T, source="Optional p80 supply alongside stable p60 pulses."),
    degradation(regulator, 0.05 / T, source="Borrow assembled katanin 20 T lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
