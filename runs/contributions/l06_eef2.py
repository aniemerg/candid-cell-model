"""One resolved translocation in the existing Q-sensitive cohort.

The ordinary translation routes retain their lumped elongation rates.
All amounts and rates here are synthetic, in U and T. The step represents
the final translocation before termination, with rapid termination assumed.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l06_queuine as q, translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Translocation(Component):
    source = (
        "R03 P13639 row 171272 (IDA, elongation factor activity). PMID "
        "30517857 mammalian 80S structures and single-molecule measurements "
        "resolve factor-bound intermediates before late GTP-dependent "
        "translocation and factor release. Assume one active eEF2 per "
        "complex, ample GTP and immediate nucleotide exchange on release. "
        "Only free factor can retire. Scale retirement and binding together "
        "if they exceed the illustrative free-factor mobilization limit."
    )
    active: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    ceiling = parameter(6 / T, nonnegative=True)
    sharing = share(active, capacity=ceiling * active, grant=proportional)
    association = parameter(4 / (U * T), nonnegative=True)
    turnover = parameter(2 / T, nonnegative=True)
    capture = cycle(
        rate=association * active * ready,
        per_cycle=[spend(1, active), spend(1, ready), form(1, bound)],
        publish_extent=True,
    )
    finish = cycle(
        rate=turnover * bound,
        per_cycle=[spend(1, bound), form(1, active), form(1, free), form(1, product)],
        publish_extent=True,
    )


active = cell.stock(cytosol, "active_eef2", U)
bound = cell.stock(cytosol, "eef2_bound_80s", U)
step = Translocation(active=active, ready=q.ready, bound=bound, free=tr.free, product=q.product)
supply = synthesis(active, 0.025 * U / T, source="Implicit EEF2 expression balances initial loss.")
loss = degradation(active, 0.05 / T, source="Synthetic slow turnover of free eEF2 over the pulse.")
parts: tuple[Component, ...] = (step, supply, loss)
start: dict[Stock, Quantity] = {active: 0.5 * U, bound: 0 * U}


# In the optional finite EEF2 pulse the only new chains enter the
# unmodified pool in l05_dph1_dph2. Retain the original mature start,
# free-factor loss, allocation and translocation components.
from runs import carrier_supply

if "EEF2" in carrier_supply.PULSES:
    parts = tuple(part for part in parts if part is not supply)
