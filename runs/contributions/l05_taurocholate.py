"""MAR01667 RHEA:47101 Q14032. Use taurine as specified by
the equation. PMID 17256745 supports human peroxisomal BAAT.
Assume small-solute exchange at the AGXT glycine rate 0.5/T,
and lump taurocholate export at 1/T without assigning a transporter.
Resolve effective ternary occupancy without implying binding order.
Borrow 1 U half scales and 1/T chemistry from glycine conjugation.
Occupied enzyme unavailable for glycine transfer and free-site loss.
Each TCA reaching BSEP retains one cholate and one taurine while
one CoA returns locally. Vary TauT supply at fixed SCPx input.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l06_baat import active, choloyl, cheno, litho, coa, peroxisome
from runs.contributions.l08_taut import taurine
from runs.contributions.l08_oatp1b1 import tca
from runs.contributions.l09_turnover import Access


class TaurineConjugation(Component):
    source = __doc__
    local: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    bile: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    choloyl: Stock = reads_amount(U)
    cheno: Stock = reads_amount(U)
    litho: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    taurine: Stock = reads_amount(U)
    tca: Stock = reads_amount(U)
    exchange = parameter(0.5 / T, nonnegative=True)
    capture = parameter(1 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    delivery = parameter(1 / T, nonnegative=True)
    enter = flow(source=taurine, target=local, rate=exchange * taurine)
    leave = flow(source=local, target=taurine, rate=exchange * local)
    _fraction = choloyl / (1 * U + choloyl + cheno + litho) * local / (1 * U + local)
    commit = cycle(rate=capture * active * _fraction,
                   per_cycle=[spend(1, active), spend(1, local), spend(1, choloyl), form(1, held)])
    amidate = cycle(rate=turnover * held,
                    per_cycle=[spend(1, held), form(1, active), form(1, coa), form(1, bile)],
                    publish_extent=True)
    export = flow(source=bile, target=tca, rate=delivery * bile, publish_total=True)


local = cell.stock(peroxisome, "taurine", U)
held = cell.stock(peroxisome, "baat_choloyl_taurine", U)
bile = cell.stock(peroxisome, "taurocholate", U)
reaction = TaurineConjugation(
    local=local,
    held=held,
    bile=bile,
    active=active,
    choloyl=choloyl,
    cheno=cheno,
    litho=litho,
    coa=coa,
    taurine=taurine,
    tca=tca,
)
parts: tuple[Component, ...] = (reaction, 
    Access(pool=active).named("free_baat_access"),
    Access(pool=local).named("peroxisomal_taurine_access"),
    Access(pool=taurine).named("cytosolic_taurine_access"),
)
start: dict[Stock, Quantity] = {
    local: 0 * U,
    held: 0 * U,
    bile: 0 * U,
}
