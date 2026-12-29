"""Extracellular first 7S junction in an alpha345 network.

R-HSA-2213207, Yurchenco and Furthmayr (1984), PMC2390958. Borrow
type IV network geometry for the alpha345 cohort. Model the subset
forming an NC1 junction first. One N-terminal end from each of four
distinct NC1 pairs joins a 7S node. Four distal ends remain available
in principle. Stop at the first node before propagation or covalent
stabilization. Do not assume alpha556 can substitute.

Count free NC1 pairs + 2 double encounters + 4 nodes to recover the
NC1 assembly extent. Each completed node contains eight protomers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_collagen_iv import collagen, paired


class SevenSJunction(Component):
    source = (
        "Resolve two successive pairwise encounters instead of a "
        "concerted fourth-order collision. The double encounter is "
        "an assumed intermediate. Borrow the NC1 association scale "
        "of 0.25/(U T) for each step and 2 T mean encounter lifetime."
    )
    arms: Stock = reads_amount(U)
    doubles: Stock = reads_amount(U)
    nodes: Stock = reads_amount(U)
    first = parameter(0.25 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    second = parameter(0.25 / (U * T), nonnegative=True)
    encounter = cycle(rate=first * arms * arms,
                      per_cycle=[spend(2, arms), form(1, doubles)])
    separate = cycle(rate=escape * doubles,
                     per_cycle=[spend(1, doubles), form(2, arms)])
    join = cycle(rate=second * doubles * doubles,
                 per_cycle=[spend(2, doubles), form(1, nodes)], publish_extent=True)


double = collagen("paired_end_encounter_345")
node = collagen("first_7s_node_345")
parts: tuple[Component, ...] = (SevenSJunction(arms=paired, doubles=double, nodes=node),)
start: dict[Stock, Quantity] = {double: 0 * U, node: 0 * U}
