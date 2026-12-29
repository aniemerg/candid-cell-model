"""P16112. How much linked aggrecan enters multivalent neural clusters?

PMID 25225104 mouse perineuronal matrix and PMID 15296743 HA-ACAN
crosslinking motivate a human TNR trimer pulse. Assume three available
lectican contacts and allow further loading after a first bridge.
Require exposed G3, exclusive with fibulin-2 (PMID 11038354). Select
a neural setting containing HAPLN1 and use the l02_acan footprint.
Do not infer net morphology or interchain versus intrachain contacts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_acan import retained
from runs.contributions.l09_turnover import Access
from runs.contributions.l11_pkd1l3 import bath
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NeuralLecticanContact(Component):
    source = (
        "Borrow fibulin-2 calcium response (half at 1 U) and unit "
        "rate per open arm. Assume 2 T single and 10 T multivalent "
        "per-contact residence, with negligible calcium depletion."
    )
    before: Stock = reads_amount(U)
    after: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    calcium: Stock = reads_amount(U)
    attach = parameter(1 / (U * T), nonnegative=True)
    detach = parameter(0.1 / T, nonnegative=True)
    load = cycle(rate=attach * before * cargo * calcium / (calcium + 1 * U),
                 per_cycle=[move(1, before, after), spend(1, cargo)], publish_extent=True)
    unload = cycle(rate=detach * after, per_cycle=[move(1, after, before), form(1, cargo)])


states = tuple(cell.stock(cytosol, f"matrix_tnr_trimer_{n}_linked_acan", U) for n in range(4))
parts: tuple[Component, ...] = (
    *(Access(pool=states[n]).named(f"tnr_open_{n}") for n in (1, 2)),
    *(NeuralLecticanContact(before=states[n], after=states[n + 1], cargo=retained,
                            calcium=bath, attach=(3 - n) / (U * T),
                            detach=(0.5 if n == 0 else (n + 1) * 0.1) / T)
      .named(f"tnr_contact_{n + 1}") for n in range(3)),
)
# Vary trimer pulse at equal HA production and compare STAB2 uptake.
# Each state retains three TNR chains plus n ACAN, n HAPLN1 and
# 10*n HA repeats. Only states 2 and 3 represent clusters.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
