"""Reactome R-HSA-5678313, PMID 20921139. BECN1, PIK3C3, PIK3R4
and ATG14 are the same initiation unit tracked in l09_ulk and
l09_pi3p. Use one preassembled unit per occupied AMBRA1 anchor.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_dynll import bound
from runs.contributions.l09_ulk import site, kinase
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BeclinRetention(Component):
    source = (
        "R-HSA-5678313. Assume only unprimed complexes bind. While "
        "anchored, the unit is unavailable for basal ULK1 priming. "
        "Borrow the 1 T unit-input capture and 2 T basal residence "
        "from the dynein light chain interaction."
    )
    anchor: Stock = reads_amount(U)
    complex_pool: Stock = reads_amount(U)
    tethered: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=association * anchor * complex_pool,
                    per_cycle=[spend(1, anchor), spend(1, complex_pool), form(1, tethered)])
    detach = cycle(rate=release * tethered,
                   per_cycle=[spend(1, tethered), form(1, anchor), form(1, complex_pool)])


class MotorRelease(Component):
    source = (
        "R-HSA-5678315. Follow Di Bartolomeo et al. PMID 20921139 "
        "Fig 2, starvation in 2F cells. Resolve release from the motor, "
        "keeping DLC with AMBRA1 during transit. Assume one ATP per "
        "regulatory mark and the l09_ulk unit-input priming rate. "
        "Deliver unprimed Beclin after 1 T on average. Assume excess "
        "phosphatase and motor allow light-chain complex return in 2 T."
    )
    ulk: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    anchor: Stock = reads_amount(U)
    available: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    return_rate = parameter(0.5 / T, nonnegative=True)
    mobilize = cycle(rate=activity * ulk * held * atp,
                     per_cycle=[spend(1, held), spend(1, atp), form(1, mobile), form(1, adp)])
    deliver = cycle(rate=delivery * mobile,
                    per_cycle=[spend(1, mobile), form(1, available), form(1, released)])
    recycle = cycle(rate=return_rate * released,
                    per_cycle=[spend(1, released), form(1, anchor), form(1, pi)])


mobile = cell.stock(cytosol, "mobile_dynll_pambra1_beclin_atg14", U)
released = cell.stock(cytosol, "mobile_dynll_pambra1", U)
tethered = cell.stock(cytosol, "dynll_ambra1_beclin_atg14", U)
retention = BeclinRetention(anchor=bound, complex_pool=site, tethered=tethered)
parts: tuple[Component, ...] = (
    MotorRelease(ulk=kinase, held=tethered, mobile=mobile, released=released,
                 anchor=bound, available=site, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=tethered).named("anchored_beclin_access"),
    retention, Access(pool=bound).named("dynll_ambra1_access"),
    Access(pool=site).named("beclin_atg14_access"),
)
# Both totals include tethered and mobile. Only DLC includes released.
# With a site pulse, binding competes with priming upstream of PI3P.
start: dict[Stock, Quantity] = {released: 0 * U, mobile: 0 * U, tethered: 0 * U}
