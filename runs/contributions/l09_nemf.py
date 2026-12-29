"""One final alanine transfer on a NEMF-bound 60S client.

R-HSA-9948458, PMIDs 33909987 and 33406423 support mammalian alanine
tailing. Resolve one transfer from a charged tRNA. Select an optional
pre-existing peptidyl-tRNA-Ala cohort with an incomplete tail so the
deacylated departing tRNA can reenter AARS1. The incoming tRNA stays
on the peptide until ANKZF1 cleavage. No assumption that all stalled
chains require this step. The direct l09_ltn1 input remains available.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_aars1 import charged, free
from runs.contributions.l06_rqc import available
from runs.contributions.l09_ltn1 import stages
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AlanineTailing(Component):
    source = (
        "One RQC slot reserves NEMF with downstream LTN1 and TCF25. "
        "Assume rapid recruitment of the latter two after extension. "
        "Retain the slot through tagging and extraction, using l06_rqc "
        "binding and l06_aars1 elongation scales. No further ATP charge "
        "after AARS1 loading. Accessory factors assumed abundant."
    )
    chain: Stock = reads_amount(U)
    slot: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    incoming: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    binding = parameter(3 / (U * T), nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    dock = cycle(rate=binding * chain * slot,
                 per_cycle=[spend(1, chain), spend(1, slot), form(1, active)])
    extend = cycle(rate=activity * active * incoming,
                   per_cycle=[move(1, active, extended), move(1, incoming, released)],
                   publish_extent=True)


chain = cell.stock(cytosol, "rqc_60s_incomplete_alanine_tail", U)
active = cell.stock(cytosol, "nemf_60s_incomplete_alanine_tail", U)
route = AlanineTailing(chain=chain, slot=available, active=active,
                       incoming=charged, released=free, extended=stages[0])
parts: tuple[Component, ...] = (route, Access(pool=charged).named("alanyl_trna_access"))
# Both states include a reserved 40S and one tRNA. Only active holds
# an RQC slot. Compare ordinary alanine elongation as this input rises.
start: dict[Stock, Quantity] = {chain: 0 * U, active: 0 * U}
