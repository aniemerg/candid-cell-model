"""PMID 32061935 supports COA6-dependent SCO1 disulfide reduction.
Resolve the competition with COX2 for reduced COA6 on the IMS face.
One encounter retains one pair until release or net transfer. No
covalent intermediate required. The resulting apo dithiol can take
copper without oxidizing COX17 through l02_coa7.donate.

At fixed COA6 and COX17 vary oxidized SCO1. Compare exposed COX2
reduction and three-bridge COX17 production. Add one SCO1 and one
COA6 to free totals per occupied intermediate, no Cu. Net conversion
moves one pair from COA6 to SCO1 with protons buffered.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_coa6 import red, ox
from runs.contributions.l02_coa7 import sco, apo
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class ScoOneReduction(Component):
    source = (
        "Borrow COA6 COX2 encounter scale. Assume equal escape and "
        "resolution at 1/T, short compared with free COA6 turnover."
    )
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    bind = parameter(1 / (U*T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    capture = cycle(rate=bind * donor * client, per_cycle=[move(1, donor, held), spend(1, client)])
    abort = cycle(rate=off * held, per_cycle=[move(1, held, donor), form(1, client)])
    reduce = cycle(rate=transfer * held, per_cycle=[move(1, held, spent), form(1, ready)],
                   publish_extent=True)


held = cell.stock(matrix, "ims_coa6_reduced_sco1_oxidized", U)
parts: tuple[Component, ...] = (
    Access(pool=held).named("coa6_sco1_resolution"),
    ScoOneReduction(donor=red, spent=ox, client=sco, held=held, ready=apo),
)
start: dict[Stock, Quantity] = {held: 0 * U}
