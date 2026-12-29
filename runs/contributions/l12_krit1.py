"""Competition at cytosolic beta1 tails, optional conserved cohorts.

CPX-983 1:1 roster and Description (ECO:0000353). Liu et al., Mol Cell
2013, PMC3684052 Fig S6A: in vitro binding of ICAP1 to KRIT1 and beta1
fragments, Kd 1.24 and 5.0 micromolar respectively. Borrow their ratio
only. With equal assumed on-rates and reference beta1 Kd of 1 U, the
KRIT1 off-rate is 1.24/5 times the beta1 off-rate. Reference dissociation
time of 1 T is synthetic. Ignore trafficking, kindlin and nuclear partition.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailCompetition(Component):
    source = "CPX-983. Assume proportional competition with a loose 3/T turnover limit."
    inhibitor: Stock = reads_amount(U)
    decoy: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    blocked: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    inhibitor_access = share(inhibitor, capacity=ceiling * inhibitor, grant=proportional)
    tail_access = share(tail, capacity=ceiling * tail, grant=proportional)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    krit_off = parameter(0.248 / T, nonnegative=True)
    sequester = cycle(rate=capture * inhibitor * decoy,
                      per_cycle=[spend(1, inhibitor), spend(1, decoy), form(1, complex_pool)])
    restore = cycle(rate=krit_off * complex_pool,
                    per_cycle=[spend(1, complex_pool), form(1, inhibitor), form(1, decoy)])
    block = cycle(rate=capture * inhibitor * tail,
                  per_cycle=[spend(1, inhibitor), spend(1, tail), form(1, blocked)])
    expose = cycle(rate=release * blocked,
                   per_cycle=[spend(1, blocked), form(1, inhibitor), form(1, tail)])


class TalinAttachment(Component):
    source = (
        "CPX-983 Description. Count only actin-associated engagements. "
        "Assume mobile polymer scales encounter opportunities without site "
        "depletion. Choose comparable capture to ICAP1 at 1 U polymer and "
        "2 T mean residence. Neither rate nor force transmission measured here."
    )
    tracks: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    talin: Stock = reads_amount(U)
    attached: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    attach = cycle(rate=capture * tracks * tail * talin,
                   per_cycle=[spend(1, tail), spend(1, talin), form(1, attached)])
    detach = cycle(rate=release * attached,
                   per_cycle=[spend(1, attached), form(1, tail), form(1, talin)])


icap = cell.stock(cytosol, "icap1", U)
krit = cell.stock(cytosol, "krit1", U)
pair = cell.stock(cytosol, "cpx983", U)
tail = cell.stock(cytosol, "beta1_tail", U)
blocked = cell.stock(cytosol, "beta1_icap1", U)
talin = cell.stock(cytosol, "talin1", U)
attached = cell.stock(cytosol, "beta1_talin1", U)
competition = TailCompetition(inhibitor=icap, decoy=krit, tail=tail, blocked=blocked, complex_pool=pair)
attachment = TalinAttachment(tracks=filament, tail=tail, talin=talin, attached=attached)
parts: tuple[Component, ...] = (competition, attachment)
# Added cohorts only. Background abundance unknown.
start: dict[Stock, Quantity] = {s: 0 * U for s in (icap, krit, pair, tail, blocked, talin, attached)}
