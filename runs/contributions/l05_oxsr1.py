"""O95747. PMID 18270262 human NCC Thr46, Thr55 and Thr60
phosphorylation by OSR1/SPAK. Thr60 dependence motivates an
ordered approximation, with Thr60 first and the other two lumped
without resolving order. Assume negligible activity until all three
marks installed. Borrow the shared SPAK unit transfer rate and
buffer Mg and protons. Use l05_wnk1's active OXSR1 and turnover.

At equal dormant NCC, ATP and SPAK, vary primed OXSR1 and compare
NCC sodium entry and WNK4 chloride feedback. Count one transporter
in the intermediate, retaining one phosphate, and three phosphates
on each newly active NCC. Include loss with retired transporter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05_wnk1 import kinase
from runs.contributions.l08_wnk4 import dormant, active, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class NccRelay(Component):
    source = __doc__
    enzyme: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    first = cycle(rate=activity * enzyme * resting * donor,
                  per_cycle=[move(1, resting, primed), move(1, donor, spent)], publish_extent=True)
    finish = cycle(rate=activity * enzyme * primed * donor / 2,
                   per_cycle=[move(1, primed, ready), move(2, donor, spent)], publish_extent=True)


primed = cell.stock(cytosol, "apical_slc12a3_pt60_only", U)
parts: tuple[Component, ...] = (
    NccRelay(enzyme=kinase, resting=dormant, primed=primed, ready=active, donor=atp_c, spent=adp_c),
    Access(pool=primed).named("pt60_ncc_access"),
    degradation(primed, 0.05 / T, source="Borrow dormant NCC 20 T lifetime."),
)
start: dict[Stock, Quantity] = {primed: 0 * U}
